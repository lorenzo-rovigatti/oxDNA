"""Run with a LEGACY_CODE=ON executable. Both temperatures use the same spring."""
import math
from pathlib import Path
import shutil
import subprocess
import sys
from tempfile import TemporaryDirectory

from check_vmmc_trap import FIXTURE, STIFF, TIMEOUT_SECONDS, _require, _spring_weight, _trap


def check_salt(binary, forces, springs, salts):
    # Isolate the external term using two particles outside the DNA2 cutoff.
    # The salt observable accumulates once per output, including step zero.
    with TemporaryDirectory() as scratch:
        run = Path(scratch)
        for name in ("op", "weights", "two.top", "initial.conf"):
            shutil.copy(FIXTURE / name, run)
        (run / "traps").write_text(forces)
        (run / "input").write_text((FIXTURE / "quick_input").read_text() + f"""
interaction_type = DNA2
salt_concentration = 0.5
data_output_1 = {{
    name = salt.dat
    print_every = 1
    col_1 = {{
        type = salt_extrapolation
        salts = {salts}
        temps = 0.1,0.12
    }}
}}
""")
        result = subprocess.run([str(binary), "input", "steps=16"], cwd=run, stdout=subprocess.DEVNULL,
                                stderr=subprocess.PIPE, text=True, timeout=TIMEOUT_SECONDS)
        if "salt_extrapolation" in result.stderr and "not found" in result.stderr:
            sys.exit("salt_extrapolation is compiled only with -DLEGACY_CODE=ON")
        _require(result.returncode == 0, f"oxDNA exited with {result.returncode}: {result.stderr[-500:]}")
        lines = (run / "initial.conf").read_text().splitlines() + (run / "trajectory.dat").read_text().splitlines()
        rows = (run / "salt.dat").read_text().splitlines()
        observed = {}
        for i, line in enumerate(rows):
            if line.startswith("t:"):
                step, salt = line.split(",")[:2]
                key = int(step.split()[1]), float(salt.split()[1])
                state, same, target = map(float, rows[i+1].split())
                _require(state == 0 and key not in observed, f"invalid salt block {key}")
                observed[key] = same, target
        total = 0.
        _require(len(lines) == 17 * 5, "incomplete salt trajectory")
        for step in range(17):
            start = 5 * step + 3
            a, b = [tuple(map(float, line.split()[:3])) for line in lines[start:start+2]]
            total += _spring_weight(a, b)**springs
            for salt in map(float, salts.split(",")):
                same, target = observed[step, salt]
                _require(same == step + 1 and math.isclose(target, total, rel_tol=1e-6),
                         f"salt {salt}, step {step}, got {same}, {target}, expected {step+1}, {total}")


if __name__ == "__main__":
    binary = Path(sys.argv[1]).resolve()
    single = _trap(0, 1, STIFF)
    pair = single + _trap(1, 0, STIFF)
    check_salt(binary, pair, 1, "0.5,1.0")
    check_salt(binary, single, 1, "1.0")
    check_salt(binary, pair * 2, 2, "0.5")
    check_salt(binary, pair + single, 2, "0.5")
    print("salt_extrapolation passed")

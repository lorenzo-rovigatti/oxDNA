"""oxpy checks of CPU VMMC with a reciprocal pair of mutual_trap entries.

Run by the oxpy level of test/TestSuite.py. The expected values are computed from
the particle coordinates. The checks cover stiffness edits between runs (which
change whether the two entries form one spring) and the directed per-particle
ext_potential values that oxpy exposes.
"""
import math
import os
from pathlib import Path
import shutil
from tempfile import TemporaryDirectory

import oxpy


def require(condition, message):
    # Not assert, which python -O removes.
    if not condition:
        raise RuntimeError(message)


def check(directory, moving, unequal_start=False):
    fixture = Path(__file__).resolve().parent
    for name in ("two.top", "initial.conf", "traps", "op", "weights"):
        shutil.copy(fixture / name, directory)
    if unequal_start:
        path = directory / "traps"
        path.write_text(path.read_text().replace("stiff = 1.6", "stiff = 3.2", 1))
    settings = (fixture / "quick_input").read_text()
    if not moving:
        settings = settings.replace("delta_translation = 0.38", "delta_translation = 0")
        settings = settings.replace("delta_rotation = 0.15", "delta_rotation = 0")
    (directory / "input").write_text(settings)
    previous = Path.cwd()
    try:
        os.chdir(directory)
        with oxpy.Context():
            manager = oxpy.OxpyManager("input")
            info = manager.config_info()
            total = 0.
            for step in range(128 if moving else 8):
                if not moving and step in (2, 4, 6):
                    a, b = {2: (1.6, 3.2), 4: (3.2, 3.2), 6: (1.6, 1.6)}[step]
                    info.forces[0].stiff = a
                    info.forces[1].stiff = b
                manager.run(1, False)
                p, q = info.particles()
                disp = [x-y for x, y in zip(p.pos, q.pos)]
                r = math.sqrt(sum((x-30*round(x/30))**2 for x in disp))
                unit = 0.5*(r-6.5)**2
                for particle, force in zip((p, q), info.forces):
                    require(math.isclose(particle.ext_potential, force.stiff*unit, abs_tol=1e-6),
                            f"ext_potential {particle.ext_potential} at step {step}, expected {force.stiff*unit}")
                if not moving and step > 0:
                    a, b = [force.stiff for force in info.forces]
                    energy = unit * (a if a == b else a+b)
                    total += 2*math.exp((1/0.1-1/0.12)*energy)
                    manager.print_configuration()
                    value = float(Path("last_hist.dat").read_text().splitlines()[-1].split()[-1])
                    require(math.isclose(value, total, rel_tol=5.1e-6),
                            f"extrapolated histogram {value} at step {step}, expected {total}")
            del p, q, force, particle, info, manager
    finally:
        os.chdir(previous)


if __name__ == "__main__":
    marker = Path("oxpy_check.dat")
    marker.unlink(missing_ok=True)
    for moving, unequal in ((False, False), (False, True), (True, False)):
        with TemporaryDirectory() as scratch:
            check(Path(scratch), moving, unequal)
    marker.write_text("passed\n")

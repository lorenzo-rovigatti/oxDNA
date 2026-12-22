"""Checks of CPU VMMC with a reciprocal pair of mutual_trap entries.

The reference values are computed here, not recorded from a simulation. In the
fixture the two particles stay beyond the range of the DNA interaction, so the
only energy is that of the spring 0.5 * k * (r - r0)^2. The duplex check uses
MC, which does not share the VMMC bookkeeping, as its reference.

Used by the VMMCMutualTrap class of test/TestSuite.py. It can also be run on its
own: python3 check_vmmc_trap.py /path/to/oxDNA

Failures raise CheckFailed rather than using assert, so that the checks still
run under python -O.
"""
import math
from pathlib import Path
import shutil
import subprocess
import sys
from tempfile import TemporaryDirectory

FIXTURE = Path(__file__).resolve().parent
# Parameters of quick_input and traps.
BOX = 30.
STIFF = 1.6
R0 = 6.5
T_SIM, T_EXTRAPOLATED = 0.1, 0.12
TIMEOUT_SECONDS = 300


class CheckFailed(Exception):
    pass


def _require(condition, message):
    if not condition:
        raise CheckFailed(message)


def _distance(a, b):
    return math.sqrt(sum((x - y - BOX * round((x - y) / BOX))**2 for x, y in zip(a, b)))


def _spring_weight(a, b):
    """Histogram weight that extrapolates a sample from T_SIM to T_EXTRAPOLATED."""
    distance = _distance(a, b)
    _require(distance >= 3, "test particles approached the interaction cutoff")
    energy = 0.5 * STIFF * (distance - R0)**2
    return math.exp((1 / T_SIM - 1 / T_EXTRAPOLATED) * energy)


def check_histogram(folder):
    """Compare the histogram increments of each resolvable sweep with the spring energy.

    The order parameter has a single state and the umbrella weights are 1, so the
    extrapolated histogram grows by one weight per VMMC attempt. With two particles,
    a sweep is two attempts. If both particles moved, each moved once, in either order.
    """
    folder = Path(folder)
    lines = (folder / "trajectory.dat").read_text().splitlines()
    frames = {}
    for i in range(0, len(lines), 5):
        step = int(lines[i].split()[-1])
        frames[step] = [tuple(map(float, line.split()[:3])) for line in lines[i+3:i+5]]

    hist = {}
    for line in (folder / "traj_hist.dat").read_text().splitlines():
        if line.startswith("#"):
            step = int(line.split(";")[0].split()[-1])
        elif line.strip():
            _, count, unbiased, same_temp, extrapolated = map(float, line.split())
            _require(count == unbiased == same_temp, f"unexpected histogram columns at step {step}")
            hist[step] = extrapolated

    checked = 0
    for step, (a, b) in frames.items():
        if step - 1 not in frames or step - 1 not in hist or step not in hist:
            continue
        old_a, old_b = frames[step - 1]
        if a == old_a or b == old_b:
            continue
        increment = hist[step] - hist[step - 1]
        end = _spring_weight(a, b)
        expected = (end + _spring_weight(a, old_b), end + _spring_weight(old_a, b))
        # Histogram::print_to_file writes six significant digits.
        tolerance = 1.1e-5 * max(hist[step], 1.)
        _require(any(abs(increment - value) <= tolerance for value in expected),
                 f"histogram increment {increment} at sweep {step}, expected one of {expected}")
        checked += 1
    _require(checked >= 3, f"only {checked} sweeps moved both particles")
    return checked


def _trap(a, b, stiffness):
    return (f"{{\ntype = mutual_trap\nparticle = {a}\nref_particle = {b}\n"
            f"stiff = {stiffness}\nr0 = {R0}\nPBC = true\n}}\n")


def _run_four(binary, directory, forces, seed):
    """Run the fixture with two extra particles placed far from the first two."""
    directory.mkdir()
    for name in ("quick_input", "op", "weights"):
        shutil.copy(FIXTURE / name, directory)
    (directory / "two.top").write_text("4 4\n" + "".join(f"{i} A -1 -1\n" for i in range(1, 5)))
    (directory / "initial.conf").write_text(
        (FIXTURE / "initial.conf").read_text() +
        "5 18 18 1 0 0 0 0 1 0 0 0 0 0 0\n12 18 18 1 0 0 0 0 1 0 0 0 0 0 0\n")
    (directory / "traps").write_text(forces)
    subprocess.run([str(binary), "quick_input", f"seed={seed}", "steps=256"], cwd=directory, check=True,
                   stdout=subprocess.DEVNULL, stderr=subprocess.DEVNULL, timeout=TIMEOUT_SECONDS)
    return [(directory / f).read_bytes() for f in ("trajectory.dat", "last_conf.dat", "last_hist.dat")]


def check_mixed(binary, seeds=(5246, 6021, 81237)):
    """A one-sided trap on particles 0-1 next to a reciprocal pair on particles 2-3.

    The two groups never interact and draw the same random numbers, so each group must
    follow the trajectory it has in a run where the other group is held by a different
    one-sided trap (which keeps its particles out of interaction range). With a
    zero-stiffness pair, the run must equal the one without the pair.
    """
    for seed in seeds:
        with TemporaryDirectory() as scratch:
            scratch = Path(scratch)
            directed = _trap(0, 1, STIFF)
            holder = _trap(2, 3, STIFF / 2)
            alone = _run_four(binary, scratch / "alone", directed + holder, seed)
            inert = _run_four(binary, scratch / "inert", directed + holder + _trap(2, 3, 0) + _trap(3, 2, 0), seed)
            _require(inert == alone, f"a zero-stiffness pair changed the run with seed {seed}")
            spring = _trap(2, 3, STIFF) + _trap(3, 2, STIFF)
            pair = _run_four(binary, scratch / "pair", _trap(0, 1, STIFF / 2) + spring, seed)
            mixed = _run_four(binary, scratch / "mixed", directed + spring, seed)
            frames = [outputs[0].splitlines() for outputs in (alone, pair, mixed)]
            _require(all(len(lines) == 7 * 256 for lines in frames), f"unexpected trajectory length with seed {seed}")
            for start in range(3, 7 * 256, 7):
                expected = frames[0][start:start+2] + frames[1][start+2:start+4]
                _require(frames[2][start:start+4] == expected,
                         f"groups not independent with seed {seed} at step {start // 7}")


def check_width(binary, seeds=(5246, 6021, 81237)):
    """Compare the sampled spring extension with its equilibrium value.

    The histogram check tests the energies of the visited states; this check
    tests how often they are visited. The distance r between the particles must
    follow the radial density r^2 exp(-(r - r0)^2 / (2 v)) with v = T / k, whose
    mean squared extension is v (r0^2 + 3 v) / (r0^2 + v), up to terms that
    vanish for r0 >> sqrt(v) (here r0 = 6.5, sqrt(v) = 0.25). Each seed gives
    2000 samples, 10 sweeps apart, after 2000 sweeps of equilibration.

    The mean of three seeds has a standard deviation of about 2%, so the 10%
    tolerance is about five standard deviations. The check detects gross errors
    in the acceptance probability (doubling the exponent of the external energy
    halves the mean squared extension), not errors of order 1%.
    """
    v = T_SIM / STIFF
    reference = v * (R0**2 + 3 * v) / (R0**2 + v)
    means = []
    for seed in seeds:
        with TemporaryDirectory() as scratch:
            run = Path(scratch)
            for name in ("quick_input", "op", "weights", "two.top", "initial.conf", "traps"):
                shutil.copy(FIXTURE / name, run)
            subprocess.run([str(binary), "quick_input", f"seed={seed}", "steps=22000", "print_conf_interval=10",
                            "print_energy_every=22000", "umbrella_sampling=0"], cwd=run, check=True,
                           stdout=subprocess.DEVNULL, stderr=subprocess.DEVNULL, timeout=TIMEOUT_SECONDS)
            lines = (run / "trajectory.dat").read_text().splitlines()
            samples = []
            for i in range(0, len(lines), 5):
                if int(lines[i].split()[-1]) <= 2000:
                    continue
                a, b = [tuple(map(float, line.split()[:3])) for line in lines[i+3:i+5]]
                distance = _distance(a, b)
                _require(3 < distance < BOX / 2, f"distance {distance} outside the checked range with seed {seed}")
                samples.append((distance - R0)**2)
            _require(len(samples) == 2000, f"{len(samples)} samples with seed {seed}, expected 2000")
            means.append(sum(samples) / len(samples))
    mean = sum(means) / len(means)
    _require(math.isclose(mean, reference, rel_tol=0.1),
             f"mean squared extension {mean} (per seed {means}), expected {reference}")
    return mean, reference


DUPLEX = FIXTURE.parents[1] / "DNA" / "DSDNA8"
DUPLEX_BOX, DUPLEX_N = 20., 16
DUPLEX_STIFF, DUPLEX_R0 = 200., 1.0


def _duplex_extension(binary, directory, sim_type, seed, steps, moves=""):
    """Mean of (r - r0)^2 for the spring between particles 0 and 15, after steps / 10 of equilibration."""
    directory.mkdir()
    shutil.copy(DUPLEX / "dsdna8.top", directory)
    shutil.copy(DUPLEX / "init.dat", directory)
    first = (DUPLEX / "init.dat").read_text().splitlines()[3].split()[:3]
    (directory / "forces").write_text(
        "".join(f"{{\ntype = mutual_trap\nparticle = {a}\nref_particle = {b}\nstiff = {DUPLEX_STIFF}\n"
                f"r0 = {DUPLEX_R0}\nPBC = true\n}}\n" for a, b in ((0, 15), (15, 0))) +
        f"{{\ntype = trap\nparticle = 0\npos0 = {', '.join(first)}\nstiff = 50\nrate = 0\ndir = 1, 0, 0\n}}\n")
    (directory / "input").write_text(f"""backend = CPU
sim_type = {sim_type}
ensemble = NVT
T = 20C
steps = {steps}
seed = {seed}
delta_translation = 0.22
delta_rotation = 0.22
verlet_skin = 0.5
small_system = 1
topology = dsdna8.top
conf_file = init.dat
external_forces = 1
external_forces_file = forces
print_conf_interval = 10
print_energy_every = {steps}
time_scale = linear
restart_step_counter = 1
trajectory_file = trajectory.dat
energy_file = energy.dat
{moves}""")
    subprocess.run([str(binary), "input"], cwd=directory, check=True,
                   stdout=subprocess.DEVNULL, stderr=subprocess.DEVNULL, timeout=TIMEOUT_SECONDS)
    lines = (directory / "trajectory.dat").read_text().splitlines()
    samples = []
    for i in range(0, len(lines), DUPLEX_N + 3):
        if int(lines[i].split()[-1]) <= steps // 10:
            continue
        a, b = [tuple(map(float, lines[i + 3 + j].split()[:3])) for j in (0, 15)]
        distance = math.sqrt(sum((x - y - DUPLEX_BOX * round((x - y) / DUPLEX_BOX))**2 for x, y in zip(a, b)))
        samples.append((distance - DUPLEX_R0)**2)
    _require(len(samples) == steps * 9 // 100, f"{len(samples)} {sim_type} samples with seed {seed}")
    return sum(samples) / len(samples)


def check_duplex(binary, seeds=(5246, 6021, 81237), steps=10000):
    """A stiff spring across the terminal base pair (particles 0 and 15) of the DSDNA8 duplex.

    Particle 0 is also held by a trap. VMMC then moves clusters that contain both
    endpoints, and the trap rejects many of them, so the spring energy kept after a
    rejected move enters the following moves. The mean of (r - r0)^2 must agree with
    that of MC, which moves one particle at a time and evaluates its external energy
    before and after each move. Both are close to T / k = 0.00049, since the spring
    dominates the fluctuations of r.

    The ratio of the two three-seed means has a standard deviation of about 9%, so
    the tolerance is a factor of two. Recomputing the spring energy while the
    cluster is only partly restored after a rejection gives a ratio above 30.
    Errors in the acceptance probability itself are left to the width check.
    """
    vmmc, mc = [], []
    for seed in seeds:
        with TemporaryDirectory() as scratch:
            scratch = Path(scratch)
            vmmc.append(_duplex_extension(binary, scratch / "vmmc", "VMMC", seed, steps))
            mc.append(_duplex_extension(binary, scratch / "mc", "MC", seed, steps))
    vmmc_mean, mc_mean = sum(vmmc) / len(vmmc), sum(mc) / len(mc)
    _require(math.isclose(vmmc_mean, mc_mean, rel_tol=0.5),
             f"VMMC mean squared extension {vmmc_mean} (per seed {vmmc}), MC {mc_mean} (per seed {mc})")
    return vmmc_mean, mc_mean


def check_mc2(binary, seeds=(5246, 6021, 81237), steps=10000):
    """Check the MC2 VMMC move alone and interleaved with translations on the duplex.

    The mean of (r - r0)^2 must be within 50% of T / k, as in check_duplex. Over 40
    groups of three seeds, the ratio of the mean to T / k had a standard deviation of
    11% with the VMMC move alone and 4% with translations, so the tolerance is more
    than four standard deviations. The old cached energies gave ratios of 20 to 35
    alone and of about 7 with translations.
    """
    cluster = """list_type = cells
move_1 = {
type = VMMC
delta_tras = 0.22
delta_rot = 0.22
}
"""
    translation = """move_2 = {
type = translation
delta = 0.08
}
"""
    means = {}
    for mode, moves in (("cluster", cluster), ("mixed", cluster + translation)):
        values = []
        for seed in seeds:
            with TemporaryDirectory() as scratch:
                values.append(_duplex_extension(binary, Path(scratch) / mode, "MC2", seed, steps, moves))
        means[mode] = sum(values) / len(values)
        # The stiff terminal spring dominates the radial fluctuations, as in check_duplex.
        reference = (273.15 + 20) / 3000 / DUPLEX_STIFF
        _require(math.isclose(means[mode], reference, rel_tol=0.5),
                 f"MC2 {mode} mean squared extension {means[mode]} (per seed {values}), expected near {reference}")
    return means


if __name__ == "__main__":
    binary = Path(sys.argv[1]).resolve()
    with TemporaryDirectory() as scratch:
        run = Path(scratch) / "quick"
        run.mkdir()
        for name in ("quick_input", "op", "weights", "two.top", "initial.conf", "traps"):
            shutil.copy(FIXTURE / name, run)
        subprocess.run([str(binary), "quick_input"], cwd=run, check=True,
                       stdout=subprocess.DEVNULL, stderr=subprocess.DEVNULL, timeout=TIMEOUT_SECONDS)
        print("histogram: %d sweeps checked" % check_histogram(run))
    check_mixed(binary)
    print("mixed: passed")
    print("width: mean squared extension %.5f, expected %.5f" % check_width(binary))
    print("duplex: mean squared extension %.6f with VMMC, %.6f with MC" % check_duplex(binary))
    print("MC2:", check_mc2(binary))

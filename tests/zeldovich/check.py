"""Check a run of the Zel'dovich plane-wave test.

Passes if the run completed and reached `aout`, kept every particle, moved none of them
across the wave (transverse displacement at round-off) and grew the displacement amplitude
as linear theory predicts. Prints the measured values, then PASSED or FAILED, and exits
non-zero on failure.

Usage: python3 check.py WORKDIR CASE
"""

import json
import math
import os
import sys

sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), ".."))
import ramsestest  # noqa: E402

# 16^3 runs grow the amplitude about 0.25% less than linear theory (force resolution).
GROWTH_TOL = 0.01  # relative error on the displacement amplitude
TRANSVERSE_TOL = 1e-8  # largest y or z displacement, box units


def check(workdir, case):
    failures = []
    with open(os.path.join(workdir, "ic.json")) as fh:
        p = json.load(fh)
    n, box = p["n"], p["boxsize"]

    with open(os.path.join(workdir, "run.log"), errors="replace") as fh:
        if "Run completed" not in fh.read():
            failures.append("run.log has no 'Run completed' (the run crashed or stopped early)")

    outputs = ramsestest.output_dirs(workdir)
    if not outputs:
        return failures + ["no outputs written"]
    final = outputs[-1]
    a_end = ramsestest.read_info(final)["aexp"]
    a_out = ramsestest.namelist_value(os.path.join(workdir, case + ".nml"), "aout")
    print("final output %s at a=%.6f (aout=%.6f)" % (os.path.basename(final), a_end, a_out))
    if abs(a_end / a_out - 1.0) > 1e-6:
        failures.append("final output at a=%g, expected aout=%g" % (a_end, a_out))

    parts = ramsestest.read_particles(final)
    print("particles: %d of %d" % (len(parts), n**3))
    if sorted(parts) != list(range(1, n**3 + 1)):
        return failures + ["particle ids are not 1..%d" % n**3]

    # Displacement from the lattice site encoded in the id (see setup.py), wrapped to [-0.5, 0.5).
    proj, transverse = 0.0, 0.0
    for pid, (x, y, z, *_) in parts.items():
        i = pid - 1
        q = [((i // n**j) % n + 0.5) / n for j in range(3)]
        d = [(c - qc + 0.5) % 1.0 - 0.5 for c, qc in zip((x, y, z), q)]
        proj += d[0] * math.sin(2.0 * math.pi * q[0])
        transverse = max(transverse, abs(d[1]), abs(d[2]))
    amplitude = 2.0 * proj / n**3
    growth = ramsestest.growth_factor(a_end, p["omega_m"], p["omega_l"]) / ramsestest.growth_factor(p["aexp"], p["omega_m"], p["omega_l"])
    expected = p["amplitude"] / box * growth
    err = amplitude / expected - 1.0
    print("amplitude: %.6e, linear theory %.6e (D ratio %.6f), relative error %+.2e (tolerance %.0e)" % (amplitude, expected, growth, err, GROWTH_TOL))
    print("largest transverse displacement: %.2e (tolerance %.0e)" % (transverse, TRANSVERSE_TOL))
    if abs(err) > GROWTH_TOL:
        failures.append("amplitude off linear theory by %+.2e" % err)
    if transverse > TRANSVERSE_TOL:
        failures.append("transverse displacement %.2e" % transverse)
    return failures


def main():
    if len(sys.argv) != 3:
        sys.exit(__doc__)
    failures = check(sys.argv[1], sys.argv[2])
    for msg in failures:
        print("FAIL: " + msg)
    print("FAILED" if failures else "PASSED")
    sys.exit(1 if failures else 0)


if __name__ == "__main__":
    main()

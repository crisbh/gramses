"""Write the initial conditions of the Zel'dovich plane-wave test into a work directory.

Particles start on an N^3 lattice, displaced along x by a single sine mode with Zel'dovich
velocities of the linear growing mode. Until shell crossing the displacement should grow as the
linear growth factor D(a). The parameters are also written to ic.json for check.py.

Usage: python3 setup.py WORKDIR
"""

import json
import math
import os
import sys

sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), ".."))
import ramsestest  # noqa: E402

PARAMS = {
    "n": 16,  # particles per dimension; the namelists use levelmin=levelmax=4
    "boxsize": 100.0,  # Mpc/h
    "aexp": 0.02,
    "omega_m": 0.3,
    "omega_l": 0.7,
    "h": 0.7,
    "amplitude": 0.5,  # displacement amplitude in Mpc/h, well before shell crossing
}

RHO_CRIT = 27.7536627  # critical density in 1e10 Msun/h per (Mpc/h)^3


def main(workdir):
    p = PARAMS
    n, box, a = p["n"], p["boxsize"], p["aexp"]
    k = 2.0 * math.pi / box
    f = ramsestest.growth_rate(a, p["omega_m"], p["omega_l"])
    hub = 100.0 * ramsestest.hubble(a, p["omega_m"], p["omega_l"])  # km/s per Mpc/h
    pos, vel, ids = [], [], []
    for iz in range(n):
        for iy in range(n):
            for ix in range(n):
                q = [(i + 0.5) * box / n for i in (ix, iy, iz)]
                psi = p["amplitude"] * math.sin(k * q[0])
                pos.append(((q[0] + psi) % box, q[1], q[2]))
                vel.append((a * hub * f * psi / math.sqrt(a), 0.0, 0.0))
                ids.append(1 + ix + n * (iy + n * iz))
    mass = p["omega_m"] * RHO_CRIT * box**3 / n**3
    ramsestest.write_gadget_ic(os.path.join(workdir, "ics.0"), pos, vel, ids, mass, a, box, p["omega_m"], p["omega_l"], p["h"])
    with open(os.path.join(workdir, "ic.json"), "w") as fh:
        json.dump(p, fh, indent=1)


if __name__ == "__main__":
    if len(sys.argv) != 2:
        sys.exit(__doc__)
    main(sys.argv[1])

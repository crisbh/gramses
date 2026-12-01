"""Helpers for the GRAMSES tests: write Gadget initial conditions, read RAMSES outputs, linear theory.

Standard library only, so the tests need nothing beyond Python 3.
"""

import glob
import math
import os
import re
import struct


def _record(payload):
    """Wrap bytes in the 4-byte length markers of a Fortran sequential unformatted record."""
    marker = struct.pack("<i", len(payload))
    return marker + payload + marker


def read_records(path):
    """Return the records of a Fortran sequential unformatted file as a list of bytes."""
    with open(path, "rb") as fh:
        data = fh.read()
    records, i = [], 0
    while i < len(data):
        (n,) = struct.unpack("<i", data[i : i + 4])
        records.append(data[i + 4 : i + 4 + n])
        i += n + 8
    return records


def write_gadget_ic(path, pos, vel, ids, mass, aexp, boxsize, omega_m, omega_l, h):
    """Write a single-file Gadget-1 snapshot holding dark-matter particles only.

    `pos` is in the units of `boxsize` (Mpc/h), `vel` in Gadget units (peculiar velocity in km/s
    divided by sqrt(a)), `mass` in 1e10 Msun/h. RAMSES reads `<initfile>.0` (pm/gadgetreadfile.f90),
    so `path` should end in `.0`. The header layout matches `gadgetheadertype` there.
    """
    npart = len(pos)
    counts = [0, npart, 0, 0, 0, 0]
    masses = [0.0, mass, 0.0, 0.0, 0.0, 0.0]
    header = struct.pack(
        "<6i6d2d2i6i2i4d2i6i3if",
        *counts,
        *masses,
        aexp,
        1.0 / aexp - 1.0,
        0,  # flag_sfr
        0,  # flag_feedback
        *counts,  # nparttotal
        0,  # flag_cooling
        1,  # numfiles
        boxsize,
        omega_m,
        omega_l,
        h,
        0,  # flag_stellarage
        0,  # flag_metals
        *([0] * 6),  # totalhighword
        0,  # flag_entropy_instead_u
        0,  # flag_doubleprecision
        0,  # flag_ic_info
        0.0,  # lpt_scalingfactor
    )
    header += b"\0" * (256 - len(header))
    flat_pos = [c for p in pos for c in p]
    flat_vel = [c for v in vel for c in v]
    with open(path, "wb") as fh:
        fh.write(_record(header))
        fh.write(_record(struct.pack("<%df" % len(flat_pos), *flat_pos)))
        fh.write(_record(struct.pack("<%df" % len(flat_vel), *flat_vel)))
        fh.write(_record(struct.pack("<%di" % npart, *ids)))


def output_dirs(workdir):
    """Return the output_NNNNN directories of a run, oldest first."""
    return sorted(glob.glob(os.path.join(workdir, "output_[0-9][0-9][0-9][0-9][0-9]")))


def read_info(outdir):
    """Return the `key = value` entries of an output's info_NNNNN.txt, as floats where possible."""
    (path,) = glob.glob(os.path.join(outdir, "info_*.txt"))
    info = {}
    with open(path) as fh:
        for line in fh:
            m = re.match(r"\s*(\w+)\s*=\s*(\S+)", line)
            if not m:
                continue
            try:
                info[m.group(1)] = float(m.group(2))
            except ValueError:
                info[m.group(1)] = m.group(2)
    return info


def read_particles(outdir):
    """Return {id: (x, y, z, vx, vy, vz)} for every particle in an output, in code units.

    Follows the record order of backup_part (pm/output_part.f90): ncpu, ndim, npart, localseed,
    nstar_tot, mstar_tot, mstar_lost, nsink, then x, y, z, vx, vy, vz, mass, id, level.
    """
    particles = {}
    for path in sorted(glob.glob(os.path.join(outdir, "part_*.out*"))):
        rec = read_records(path)
        (ndim,) = struct.unpack("<i", rec[1])
        (npart,) = struct.unpack("<i", rec[2])
        if npart == 0:
            continue
        cols = [struct.unpack("<%dd" % npart, rec[8 + k]) for k in range(2 * ndim)]
        idrec = rec[8 + 2 * ndim + 1]
        idfmt = "<%di" % npart if len(idrec) == 4 * npart else "<%dq" % npart
        for j, pid in enumerate(struct.unpack(idfmt, idrec)):
            particles[pid] = tuple(c[j] for c in cols)
    return particles


def namelist_value(path, key):
    """Return the last value assigned to `key` in a Fortran namelist file, as a float."""
    with open(path) as fh:
        text = fh.read()
    values = re.findall(r"^\s*%s\s*=\s*([^\n/!]+)" % re.escape(key), text, re.MULTILINE | re.IGNORECASE)
    if not values:
        raise KeyError(key)
    last = values[-1].replace(" ", "").rstrip(",").split(",")[-1]
    return float(last.lower().replace("d", "e"))


def hubble(a, omega_m, omega_l):
    r"""$H(a)/H_0$ for matter, curvature and a cosmological constant."""
    omega_k = 1.0 - omega_m - omega_l
    return math.sqrt(omega_m / a**3 + omega_k / a**2 + omega_l)


def growth_factor(a, omega_m, omega_l, steps=20000):
    r"""Linear growing mode $D(a) \propto H(a) \int_0^a \mathrm{d}a' / (a' H(a'))^3$ (unnormalised)."""
    da = a / steps
    total = 0.0
    for i in range(steps):
        x = (i + 0.5) * da
        total += da / (x * hubble(x, omega_m, omega_l)) ** 3
    return hubble(a, omega_m, omega_l) * total


def growth_rate(a, omega_m, omega_l, eps=1e-4):
    r"""$f = \mathrm{d}\ln D / \mathrm{d}\ln a$, by central differences."""
    up = math.log(growth_factor(a * (1 + eps), omega_m, omega_l))
    down = math.log(growth_factor(a * (1 - eps), omega_m, omega_l))
    return (up - down) / (math.log(1 + eps) - math.log(1 - eps))

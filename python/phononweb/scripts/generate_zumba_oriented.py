#!/usr/bin/env python3
"""
generate_zumba_oriented.py

Write zumbadb/ZMO_oriented.json, the Gamma-point data from which the ZMO
page computes Raman spectra for any light direction (the "Oriented" view):
force constants, masses, eps_inf, Born effective charges and the DFPT Raman
tensor dchi/du, all read from the ph.x dynamical-matrix file (zmo.dyn,
lraman = epsil = .true.).

The page adds the non-analytic term for the phonon wave vector q along the
light, diagonalises, and contracts the Raman tensor with the displacements,
so polar modes come out as TO, LO or mixed. A simple acoustic sum rule is
imposed on the force constants and the Born charges (charge neutrality).

The Raman intensities follow generate_zumba_jsons.py (same contraction,
|e_s . R . e_i|^2 times the Stokes factor at 300 K), so q along x, y or z
reproduces the 27 Porto-geometry files up to one overall factor.

Usage:
    python3 -m phononweb.scripts.generate_zumba_oriented --dyn zmo.dyn --out zumbadb/ZMO_oriented.json
"""

from __future__ import annotations

import argparse
import json
import re

import numpy as np

AMU_RY = 911.44424310865645        # Rydberg atomic mass unit / amu (QE)
RY_TO_CMM1 = 109737.31570111268     # sqrt(Ry units) -> cm-1 (QE)
BOHR_A = 0.529177210903

_FLOAT = r"[-+]?\d*\.\d+(?:[eE][-+]?\d+)?"


def parse_dyn(fname):
    with open(fname) as fh:
        lines = fh.read().splitlines()
    head = lines[2].split()
    ntyp, nat, ibrav = int(head[0]), int(head[1]), int(head[2])
    celldm = [float(x) for x in head[3:9]]
    if ibrav != 4:
        raise ValueError("only the hexagonal cell (ibrav = 4) is handled")
    alat = celldm[0]
    lattice = np.array([[1.0, 0.0, 0.0], [-0.5, np.sqrt(3) / 2, 0.0], [0.0, 0.0, celldm[2]]]) * alat  # bohr

    type_mass, type_name = {}, {}
    for line in lines[3:3 + ntyp]:
        m = re.match(r"\s*(\d+)\s+'(\S+)\s*'\s+(\S+)", line)
        type_name[int(m.group(1))] = m.group(2)
        type_mass[int(m.group(1))] = float(m.group(3)) / AMU_RY
    types, pos = [], []
    for line in lines[3 + ntyp:3 + ntyp + nat]:
        p = line.split()
        types.append(int(p[1]))
        pos.append([float(x) * alat for x in p[2:5]])

    i0 = next(i for i, l in enumerate(lines) if "Dynamical  Matrix in cartesian axes" in l)
    phi = np.zeros((3 * nat, 3 * nat))
    i = i0 + 1
    while i < len(lines) and "Dielectric" not in lines[i]:
        m = re.match(r"^\s*(\d+)\s+(\d+)\s*$", lines[i])
        if m:
            a, b = int(m.group(1)) - 1, int(m.group(2)) - 1
            for r in range(3):
                v = [float(x) for x in lines[i + 1 + r].split()]
                phi[3 * a + r, 3 * b:3 * b + 3] = v[0::2]
            i += 4
        else:
            i += 1

    def block(start, count):
        return np.array([[float(x) for x in lines[start + k].split()] for k in range(count)])

    i = next(i for i, l in enumerate(lines) if "Dielectric Tensor" in l)
    eps = block(i + 2, 3)
    i = next(i for i, l in enumerate(lines) if "Effective Charges E-U" in l)
    zstar = np.zeros((nat, 3, 3))
    j = i + 1
    for s in range(nat):
        while "atom #" not in lines[j]:
            j += 1
        zstar[s] = block(j + 1, 3)
        j += 4
    i = next(i for i, l in enumerate(lines) if "Raman tensor" in l)
    raman = np.zeros((nat, 3, 3, 3))
    j = i + 1
    while j < len(lines):
        m = re.match(r"\s*atom #\s*(\d+)\s+pol.\s*(\d+)", lines[j])
        if m:
            raman[int(m.group(1)) - 1, int(m.group(2)) - 1] = block(j + 1, 3)
            j += 4
            continue
        if "Diagonalizing" in lines[j]:
            break
        j += 1

    return {
        "lattice": lattice, "positions": np.array(pos), "types": types,
        "names": [type_name[t] for t in types], "masses": np.array([type_mass[t] for t in types]),
        "phi": phi, "eps": eps, "zstar": zstar, "raman": raman,
    }


def impose_asr(d):
    phi = 0.5 * (d["phi"] + d["phi"].T)
    nat = len(d["masses"])
    for s in range(nat):
        for a in range(3):
            for b in range(3):
                phi[3 * s + a, 3 * s + b] -= sum(phi[3 * s + a, 3 * t + b] for t in range(nat))
    phi = 0.5 * (phi + phi.T)       # the self-term correction is not symmetric in a, b
    z = d["zstar"] - d["zstar"].mean(axis=0)
    return {**d, "phi": phi, "zstar": z}


def nac(d, q):
    """Non-analytic force constants (Ry/bohr^2) for the unit vector q."""
    q = np.asarray(q, float)
    if not np.any(q):
        return 0.0
    q = q / np.linalg.norm(q)
    vol = abs(np.linalg.det(d["lattice"]))
    qz = np.einsum("a,sab->sb", q, d["zstar"]).reshape(-1)
    return 8 * np.pi / vol * np.outer(qz, qz) / (q @ d["eps"] @ q)


def modes(d, q=None):
    """Frequencies (cm-1), displacements u = e/sqrt(m) [mode][atom][axis]."""
    m = np.repeat(d["masses"], 3)
    phi = d["phi"] + (nac(d, q) if q is not None else 0.0)
    dyn = phi / np.sqrt(np.outer(m, m)) / AMU_RY
    w2, e = np.linalg.eigh(dyn)
    f = np.sign(w2) * np.sqrt(np.abs(w2)) * RY_TO_CMM1
    u = (e / np.sqrt(m)[:, None]).T.reshape(len(f), -1, 3)
    return f, u


def raman_tensors(d, u):
    return np.einsum("sgab,nsg->nab", d["raman"], u)


def stokes(f, temperature=300.0):
    from scipy.constants import c, h, k
    f = np.asarray(f, float)
    out = np.zeros_like(f)
    ok = f > 1.0
    x = f[ok] * 1e2 * c
    out[ok] = (1.0 / np.expm1(h * x / (k * temperature)) + 1.0) / x
    return out


def build(dyn_file):
    d = impose_asr(parse_dyn(dyn_file))
    return {
        "name": "Zn2Mo3O8",
        "source": "ph.x Gamma point (zmo.dyn): force constants, eps_inf, Born charges, Raman tensor; simple ASR",
        "units": {"lattice": "bohr", "positions": "bohr", "masses": "amu", "force_constants": "Ry/bohr^2",
                  "raman": "A^2 (QE), [atom][displacement][a][b]"},
        "lattice": d["lattice"].tolist(),
        "positions": d["positions"].tolist(),
        "atom_types": d["names"],
        "masses": d["masses"].tolist(),
        "force_constants": np.round(d["phi"], 10).tolist(),
        "eps_inf": d["eps"].tolist(),
        "born_charges": d["zstar"].tolist(),
        "raman_tensor": d["raman"].tolist(),
        "temperature": 300.0,
    }


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    ap.add_argument("--dyn", required=True)
    ap.add_argument("--out", required=True)
    args = ap.parse_args(argv)
    data = build(args.dyn)
    with open(args.out, "w") as fh:
        json.dump(data, fh, separators=(",", ":"))


if __name__ == "__main__":
    main()

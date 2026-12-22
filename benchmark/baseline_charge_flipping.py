"""
Baseline: charge flipping (Oszlanyi & Suto 2004) followed by peak picking.

Usage:  python3 baseline_charge_flipping.py <benchmark folder> <output folder> ID [ID ...] [--data <folder>]

Uses only what a method is allowed to use: the cell, the space group, the
number of non-hydrogen atoms and the d<cut>.hkl file.  The space group is used
only to fill the full sphere of reflections; the search itself runs in P1.
Writes <output folder>/ID_d<cut>.xyz (all atoms in the cell) and prints the
score of each.  This is a floor: charge flipping is known to need data near
atomic resolution.
"""
import json
import os
import sys

import gemmi
import numpy as np

from score import load_truth, score, SOLVED

TAU = 2j * np.pi


def full_sphere(path, sg):
    """Expand unique reflections to every symmetry copy.  Returns hkl array and |F|."""
    amp = {}
    ops = [np.array(op.rot) // 24 for op in sg.operations()]
    for ln in open(path):
        f = ln.split()
        h = np.array([int(v) for v in f[:3]])
        a = np.sqrt(max(float(f[3]), 0.0))
        for r in ops:
            k = tuple(int(v) for v in h @ r)
            amp[k] = a
            amp[(-k[0], -k[1], -k[2])] = a
    amp[(0, 0, 0)] = 0.0
    hkl = np.array(sorted(amp))
    return hkl, np.array([amp[tuple(h)] for h in hkl])


def normalise(hkl, amp, cell):
    """|E|: divide by the root mean square amplitude at that resolution."""
    s2 = np.array([1.0 / cell.calculate_d(list(map(int, h))) ** 2 for h in hkl])
    nb = max(1, len(hkl) // 80)
    edges = np.quantile(s2, np.linspace(0, 1, nb + 1))
    E = amp.copy()
    for a, b in zip(edges[:-1], edges[1:]):
        m = (s2 >= a) & (s2 <= b)
        E[m] = amp[m] / np.sqrt(np.mean(amp[m] ** 2) + 1e-12)
    return E


def flip(hkl, E, rng, iters=400, kdelta=1.1):
    zero = np.all(hkl == 0, axis=1)                 # F(000) is left free
    n = int(np.abs(hkl).max())
    G = 2 * n + 2                                   # coarse grid for the iterations
    ix = (hkl[:, 0] % G, hkl[:, 1] % G, hkl[:, 2] % G)
    grid = np.zeros((G, G, G), complex)
    grid[ix] = E * np.exp(TAU * rng.random(len(hkl)))
    F = grid[ix]
    best = (np.inf, None)
    for _ in range(iters):
        grid[:] = 0
        grid[ix] = F
        rho = np.fft.ifftn(grid).real
        rho = np.where(rho < kdelta * rho.std(), -rho, rho)
        Gf = np.fft.fftn(rho)[ix]
        R = np.abs(np.abs(Gf) - E)[~zero].sum() / E.sum()
        F = np.where(zero, Gf, E * np.exp(1j * np.angle(Gf)))
        if R < best[0]:
            best = (R, F.copy())
    G = 4 * n + 4                                   # fine grid for the final map
    grid = np.zeros((G, G, G), complex)
    grid[(hkl[:, 0] % G, hkl[:, 1] % G, hkl[:, 2] % G)] = best[1]
    return best[0], np.fft.ifftn(grid).real


def peaks(rho, n_atoms, cell, dmin=1.1):
    G = rho.shape[0]
    orth = np.array(cell.orth.mat.tolist())
    top = np.argsort(rho.ravel())[::-1][:max(20000, 200 * n_atoms)]
    pos = np.array(np.unravel_index(top, rho.shape)).T / G
    out = []
    for p in pos:
        if len(out) == n_atoms:
            break
        if out:
            d = (np.array(out) - p + 0.5) % 1.0 - 0.5
            if np.linalg.norm(d @ orth.T, axis=1).min() < dmin:
                continue
        out.append(p)
    return np.array(out)


def solve(bench, cid, cut, rng, starts=3, data=None):
    meta, sg, cell, truth = load_truth(bench, cid)
    hkl, amp = full_sphere(os.path.join(data or bench, "entries", cid, "d%s.hkl" % cut), sg)
    if len(hkl) < 10:
        return None, 0.0
    E = normalise(hkl, amp, cell)
    runs = [flip(hkl, E, rng) for _ in range(starts)]
    R, rho = min(runs, key=lambda r: r[0])
    atoms = peaks(rho, meta["non_h_atoms_in_cell"], cell)
    return atoms, score(truth, atoms, cell)


if __name__ == "__main__":
    bench, out = sys.argv[1], sys.argv[2]
    os.makedirs(out, exist_ok=True)
    rng = np.random.default_rng(0)
    args = sys.argv[3:]
    data = None
    if "--data" in args:                      # read intensities from another folder (no-data control)
        data = args[args.index("--data") + 1]
        args = [a for a in args if a not in ("--data", data)]
    for cid in args:
        meta = json.load(open(os.path.join(bench, "entries", cid, "meta.json")))
        line = [cid]
        for cut in meta["cuts"]:
            atoms, frac = solve(bench, cid, cut, rng, data=data)
            if atoms is not None:
                np.savetxt(os.path.join(out, "%s_d%s.xyz" % (cid, cut)), atoms, fmt="C %.5f %.5f %.5f")
            line.append("%s:%.2f%s" % (cut, frac, "*" if frac >= SOLVED else ""))
        print(" ".join(line), flush=True)

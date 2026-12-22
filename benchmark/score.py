"""
Score a submitted structure against the published one.

Usage:  python3 score.py <benchmark folder> ID <submission file> [--asu]

The submission is a text file with one atom per line:  element x y z
(fractional coordinates in the cell given in meta.json).  By default it must
list every non-hydrogen atom in the unit cell.  With --asu it lists one
asymmetric unit and is expanded with the space group in meta.json.

The answer may sit at any origin and in either hand; the scorer finds the best
shift.  An atom counts as found when a submitted atom lies within 0.5 A of it
(each submitted atom can be used once).  A structure counts as solved when at
least 80 % of the atoms are found and the submission has no more than 10 %
extra atoms.
"""
import json
import os
import sys

import gemmi
import numpy as np

TOL = 0.5          # angstrom
SOLVED = 0.8       # fraction of atoms found


def expand(xyz, sg):
    """All symmetry copies in the cell, duplicates removed."""
    out = []
    for op in sg.operations():
        rot = np.array(op.rot) / 24.0
        tr = np.array(op.tran) / 24.0
        out.append((xyz @ rot.T + tr) % 1.0)
    allp = np.vstack(out)
    keep = []
    for i, p in enumerate(allp):
        if not any(np.abs((p - allp[j] + 0.5) % 1 - 0.5).max() < 1e-3 for j in keep):
            keep.append(i)
    return allp[keep]


def read_atoms(path):
    rows = [ln.split() for ln in open(path) if ln.strip() and not ln.startswith("#")]
    return [r[0] for r in rows], np.array([[float(v) for v in r[1:4]] for r in rows])


def count(truth, sub, orth):
    """Atoms of truth with their own submitted atom within TOL (greedy, closest first)."""
    d = (truth[:, None, :] - sub[None, :, :] + 0.5) % 1.0 - 0.5
    dist = np.linalg.norm(d @ orth.T, axis=2)
    pairs = np.argwhere(dist < TOL)
    order = np.argsort(dist[pairs[:, 0], pairs[:, 1]])
    used_t, used_s, shift = set(), set(), []
    for i, j in pairs[order]:
        if i not in used_t and j not in used_s:
            used_t.add(i); used_s.add(j); shift.append(d[i, j])
    return len(used_t), (np.mean(shift, axis=0) if shift else np.zeros(3))


def score(truth, sub, cell):
    """Best fraction of truth atoms found over origin shifts and both hands."""
    orth = np.array(cell.orth.mat.tolist())
    best = 0
    for hand in (1.0, -1.0):
        s = (hand * sub) % 1.0
        # candidate shifts: put one of 16 submitted atoms, spread through the list, on each true atom
        for j in sorted(set(np.linspace(0, len(s) - 1, min(16, len(s))).astype(int))):
            for i in range(len(truth)):
                t = truth[i] - s[j]
                n, dt = count(truth, (s + t) % 1.0, orth)
                if n > max(best, 2):
                    n2, _ = count(truth, (s + t + dt) % 1.0, orth)
                    n = max(n, n2)
                best = max(best, n)
    return best / len(truth)


def load_truth(bench, cid):
    meta = json.load(open(os.path.join(bench, "entries", cid, "meta.json")))
    sg = gemmi.SpaceGroup(meta["space_group"])
    cell = gemmi.UnitCell(*meta["cell"])
    _, xyz = read_atoms(os.path.join(bench, "truth", cid + ".xyz"))
    return meta, sg, cell, expand(xyz, sg)


def score_file(bench, cid, path, asu=False):
    meta, sg, cell, truth = load_truth(bench, cid)
    _, sub = read_atoms(path)
    if asu:
        sub = expand(sub, sg)
    frac = score(truth, sub, cell)
    ok = frac >= SOLVED and len(sub) <= 1.1 * len(truth)
    return frac, ok, len(sub), len(truth)


if __name__ == "__main__":
    frac, ok, ns, nt = score_file(sys.argv[1], sys.argv[2], sys.argv[3], "--asu" in sys.argv)
    print("%s: %.0f%% of %d atoms found (%d submitted) -> %s" % (sys.argv[2], 100 * frac, nt, ns, "SOLVED" if ok else "not solved"))

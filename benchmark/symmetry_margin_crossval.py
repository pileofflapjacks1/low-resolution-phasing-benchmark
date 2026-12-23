"""
Can data held back INSIDE the cut expose wrong structures?

Usage:  python3 symmetry_margin_crossval.py <benchmark folder> ID starts cut

The reflections of one cut are split at random into five parts.  For each part
in turn, the search of symmetry_margin.py is run on the other four and the
held-back part is used only to compute a "free R".  The published structure,
refined on the same four parts, gives the reference.  No reflection beyond the
cut is used anywhere.

Output, one line per fold:
  ID sg n_asu cut fold fitted held_back rho_fitted | truth R Rfree frac | per start R/Rfree/frac
"""
import os
import sys
import time

import numpy as np

from score import read_atoms
from symmetry_margin import Model, ZNUM, TAU

FOLDS = 5


def subset(m, k):
    m.H, m.A = m.H[k], m.A[k]
    m.HR = [m.H @ r for r in m.rot]; m.ph = [np.exp(TAU * (m.H @ t)) for t in m.tran]


if __name__ == "__main__":
    bench, cid, starts, cut = sys.argv[1], sys.argv[2], int(sys.argv[3]), sys.argv[4]
    rng = np.random.default_rng(int(cid) % 100000 + 23)
    full = Model(bench, cid, cut)
    H, A = full.H.copy(), full.A.copy()
    fold = rng.permutation(len(A)) % FOLDS
    el, tp = read_atoms(os.path.join(bench, "truth", cid + ".xyz"))
    w = np.array([ZNUM[e] for e in el], float); w /= np.sqrt((w ** 2).sum())
    n = len(tp)
    for f in range(FOLDS):
        t0 = time.time()
        m = Model(bench, cid, cut); subset(m, fold != f)
        fH, fA = H[fold == f], A[fold == f]
        fHR = [fH @ r for r in m.rot]; fph = [np.exp(TAU * (fH @ t)) for t in m.tran]

        def free_R(pos, ww):
            a = np.abs(sum(p * (np.exp(TAU * (hr @ pos.T)) @ ww) for hr, p in zip(fHR, fph)))
            s = (a * fA).sum() / max((a * a).sum(), 1e-12)
            return np.abs(s * a - fA).sum() / fA.sum()

        tp2, Rt = m.anneal(tp % 1.0, w, rng, 800 * n, 1e-9, 1e-9, 0.05, 0.01)
        out = []
        for _ in range(starts):
            ws = w[rng.permutation(n)]
            pos = m.random_start(n, rng)
            pos, R = m.anneal(pos, ws, rng, 6000 * n, 0.03, 0.001, 0.6, 0.03)
            pos, R = m.anneal(pos, ws, rng, 800 * n, 1e-9, 1e-9, 0.03, 0.01)
            out.append((R, free_R(pos, ws), m.right(pos)))
        dof = 3 * n - {"P1211": 1}.get(m.meta["space_group"].replace(" ", ""), 0)
        print(cid, m.meta["space_group"].replace(" ", ""), n, cut, f, len(m.A), len(fA), "%.2f" % (len(m.A) / dof),
              "| truth %.3f %.3f %.2f |" % (Rt, free_R(tp2, w), m.right(tp2)),
              " ".join("%.3f/%.3f/%.2f" % o for o in out), "| %.0fs" % (time.time() - t0), flush=True)

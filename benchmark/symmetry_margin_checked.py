"""
Symmetry test with held-back reflections, asked for by the second review.

Usage:  python3 symmetry_margin_checked.py <benchmark folder> ID starts cut [cut ...]

Same search as symmetry_margin.py.  In addition the shell just beyond the cut
(0.8 x cut <= d < cut), taken from the next finer file, is never fitted, and
its R ("free R") is reported for the refined published structure and for every
start.

Output, one line per cut:
  ID sg n_asu cut reflections rho free_reflections | truth R Rfree frac | per start R/Rfree/frac
"""
import os
import sys
import time

import numpy as np

from score import read_atoms
from symmetry_margin import Model, ZNUM, TAU

FINER = {"2.5": "2.0", "2.0": "1.7", "1.7": "1.5"}


def free_set(bench, cid, cut, m):
    f = Model(bench, cid, FINER[cut])
    d = np.array([f.cell.calculate_d([int(v) for v in h]) for h in f.H])
    k = (d < float(cut) - 1e-6) & (d >= 0.8 * float(cut))
    H, A = f.H[k], f.A[k]
    HR = [H @ r for r in m.rot]; ph = [np.exp(TAU * (H @ t)) for t in m.tran]
    def free_R(pos, w):
        a = np.abs(sum(p * (np.exp(TAU * (hr @ pos.T)) @ w) for hr, p in zip(HR, ph)))
        s = (a * A).sum() / max((a * a).sum(), 1e-12)
        return np.abs(s * a - A).sum() / A.sum()
    return len(A), free_R


def run(bench, cid, cut, starts, rng):
    m = Model(bench, cid, cut)
    nf, free_R = free_set(bench, cid, cut, m)
    el, tp = read_atoms(os.path.join(bench, "truth", cid + ".xyz"))
    w = np.array([ZNUM[e] for e in el], float)
    w /= np.sqrt((w ** 2).sum())
    n = len(tp)
    tp2, Rt = m.anneal(tp % 1.0, w, rng, 800 * n, 1e-9, 1e-9, 0.05, 0.01)
    out = []
    for _ in range(starts):
        ws = w[rng.permutation(n)]
        pos = m.random_start(n, rng)
        pos, R = m.anneal(pos, ws, rng, 6000 * n, 0.03, 0.001, 0.6, 0.03)
        pos, R = m.anneal(pos, ws, rng, 800 * n, 1e-9, 1e-9, 0.03, 0.01)
        out.append((R, free_R(pos, ws), m.right(pos)))
    c = m.meta["cuts"][cut]
    return m.meta["space_group"].replace(" ", ""), n, c["reflections"], c["rho"], nf, (Rt, free_R(tp2, w), m.right(tp2)), out


if __name__ == "__main__":
    bench, cid, starts = sys.argv[1], sys.argv[2], int(sys.argv[3])
    rng = np.random.default_rng(int(cid) % 100000 + 11)
    for cut in sys.argv[4:]:
        t0 = time.time()
        sg, n, M, rho, nf, tr, out = run(bench, cid, cut, starts, rng)
        print(cid, sg, n, cut, M, "%.2f" % rho, nf, "| truth %.3f %.3f %.2f |" % tr,
              " ".join("%.3f/%.3f/%.2f" % o for o in out), "| %.0fs" % (time.time() - t0), flush=True)

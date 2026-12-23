"""
Does the held-back R fall as a structure gets closer to right?

Usage:  python3 experiments/cv_gradient.py <benchmark folder> ID cut

The published structure has a random share of its atoms replaced by random
positions, is refined at zero temperature on four fifths of the data, and is
scored on the held-back fifth (all five parts in turn, averaged).

Output, one line per share kept:  ID n kept | fitted R | held-back R | atoms right after refinement
"""
import os, sys
import numpy as np
sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
from score import read_atoms
from symmetry_margin import Model, ZNUM, TAU

bench, cid, cut = sys.argv[1:4]
rng = np.random.default_rng(int(cid) % 100000 + 41)
full = Model(bench, cid, cut)
H, A = full.H.copy(), full.A.copy()
fold = rng.permutation(len(A)) % 5
el, tp = read_atoms(os.path.join(bench, "truth", cid + ".xyz"))
w = np.array([ZNUM[e] for e in el], float); w /= np.sqrt((w ** 2).sum())
n = len(tp)
for keep in (1.0, 0.85, 0.7, 0.5, 0.3, 0.0):
    for rep in range(2 if keep < 1 else 1):
        Rs, Fs, fr = [], [], []
        k = rng.permutation(n)[:int(round(keep * n))]
        for f in range(5):
            m = Model(bench, cid, cut)
            m.H, m.A = H[fold != f], A[fold != f]
            m.HR = [m.H @ r for r in m.rot]; m.ph = [np.exp(TAU * (m.H @ t)) for t in m.tran]
            pos = m.random_start(n, rng)
            pos[k] = tp[k] % 1.0
            pos, R = m.anneal(pos, w, rng, 800 * n, 1e-9, 1e-9, 0.05, 0.01)
            fH, fA = H[fold == f], A[fold == f]
            a = np.abs(sum(np.exp(TAU * (fH @ t)) * (np.exp(TAU * ((fH @ r) @ pos.T)) @ w) for r, t in zip(m.rot, m.tran)))
            s = (a * fA).sum() / max((a * a).sum(), 1e-12)
            Rs.append(R); Fs.append(np.abs(s * a - fA).sum() / fA.sum()); fr.append(m.right(pos))
        print(cid, n, "%.2f" % keep, "| %.3f | %.3f | %.2f" % (np.mean(Rs), np.mean(Fs), np.mean(fr)), flush=True)

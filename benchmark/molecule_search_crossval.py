"""
Does cross-validation pick the true structure out of real search results?

Usage:  python3 molecule_search_crossval.py <benchmark folder> ID starts cut

The reflections of one cut are split at random into five parts.  For each part
in turn the molecule-known search (with the overlap check of
molecule_search_checked.py) is run on the other four, and the held-back part
is used only for a "free R".  The published structure, refined on the same
four parts, is reported for reference.  No reflection beyond the cut is used.

Output, one line per fold:
  ID sg atoms fragments unknowns cut fold fitted held_back rho_fitted | truth R Rfree frac | per start R/Rfree/frac
"""
import sys
import time

import numpy as np

from molecule_search_checked import Checked

FOLDS = 5


class Fold(Checked):
    def __init__(self, bench, cid, cut, fold, f):
        Checked.__init__(self, bench, cid, cut)
        m = self.m
        self.fH, self.fA = m.H[fold == f], m.A[fold == f]
        self.fHR = [self.fH @ r for r in m.rot]; self.fph = [np.exp(2j * np.pi * (self.fH @ t)) for t in m.tran]
        k = fold != f
        m.H, m.A = m.H[k], m.A[k]
        m.HR = [m.H @ r for r in m.rot]; m.ph = [np.exp(2j * np.pi * (m.H @ t)) for t in m.tran]


if __name__ == "__main__":
    bench, cid, starts, cut = sys.argv[1], sys.argv[2], int(sys.argv[3]), sys.argv[4]
    rng = np.random.default_rng(int(cid) % 100000 + 31)
    fold = rng.permutation(len(Checked(bench, cid, cut).m.A)) % FOLDS
    for f in range(FOLDS):
        t0 = time.time()
        s = Fold(bench, cid, cut, fold, f)

        def report(st, R):
            return (R, s.free_R(s.coords(st)), s.right(st))

        truth_state = [(fr.centre @ s.inv.T, np.eye(3), np.zeros(len(fr.tors))) for fr in s.frags]
        ts, Rt = s.anneal(truth_state, rng, 300 * s.unknowns, 1e-9, 1e-9, 0.03, 0.005)
        out = []
        for _ in range(starts):
            st = s.random_state(rng)
            st, R = s.anneal(st, rng, 5000 * s.unknowns, 0.04, 0.002, 1.0, 0.05)
            st, R = s.anneal(st, rng, 300 * s.unknowns, 1e-9, 1e-9, 0.03, 0.005)
            out.append(report(st, R))
        print(cid, s.m.meta["space_group"].replace(" ", ""), s.n, len(s.frags), s.unknowns, cut, f, len(s.m.A), len(s.fA),
              "%.2f" % (len(s.m.A) / s.unknowns), "| truth %.3f %.3f %.2f |" % report(ts, Rt),
              " ".join("%.3f/%.3f/%.2f" % o for o in out), "| %.0fs" % (time.time() - t0), flush=True)

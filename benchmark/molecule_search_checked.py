"""
Molecule-known search with two checks asked for by the second review.

Usage:  python3 molecule_search_checked.py <benchmark folder> ID starts cut [cut ...]

Differences from molecule_search.py:
  1. Overlap check.  Atoms of different molecules (different fragments, or
     symmetry or lattice copies of the same one) closer than CONTACT count as
     overlaps.  A move that raises the number of overlaps is rejected, and
     random starts are drawn until one has none (best of 200 otherwise).  The
     published structure is refined under the same rule.
  2. Held-back reflections.  The shell just beyond the cut (0.8 x cut <= d < cut),
     taken from the next finer file, is never fitted.  Its R ("free R") is
     reported for the refined published structure and for every start.

Output, one line per cut:
  ID sg atoms fragments unknowns cut reflections rho free_reflections | truth R Rfree frac overlaps | per start R/Rfree/frac/overlaps
"""
import os
import sys
import time

import numpy as np

from molecule_search import Search, rot_matrix
from symmetry_margin import Model

CONTACT = 2.2
FINER = {"4.0": "2.5", "3.0": "2.5", "2.5": "2.0", "2.0": "1.7", "1.7": "1.5"}


class Checked(Search):
    def __init__(self, bench, cid, cut):
        c = float(cut)
        Search.__init__(self, bench, cid, "2.5" if c > 2.5 else cut, c if c > 2.5 else None)
        m = self.m
        f = Model(bench, cid, FINER[cut])
        d = np.array([f.cell.calculate_d([int(v) for v in h]) for h in f.H])
        k = (d < c - 1e-6) & (d >= 0.8 * c)
        self.fH, self.fA = f.H[k], f.A[k]
        self.fHR = [self.fH @ r for r in m.rot]; self.fph = [np.exp(2j * np.pi * (self.fH @ t)) for t in m.tran]
        self.frag_of = np.zeros(self.n, int)
        for i, fr in enumerate(self.frags):
            self.frag_of[fr.idx] = i
        nop = len(m.rot)
        # pair (asu atom a, copy op o of atom b) is intramolecular when o is the identity and same fragment
        same = self.frag_of[:, None] == self.frag_of[None, :]
        self.intra = np.zeros((self.n, nop, self.n), bool)
        self.intra[:, 0, :] = same
        self.G = m.G
        # A molecule that sits on a symmetry element is bonded to its own copy.  Pairs
        # that are bonded, or share a bonded neighbour, across the element in the
        # published structure (closer than 2.6 A there) are not overlaps.
        self.exempt = np.zeros_like(self.intra)
        placed = self.coords([(f.centre @ self.inv.T, np.eye(3), np.zeros(len(f.tors))) for f in self.frags])
        d2, intra = self._pairs(placed)
        self.exempt = (d2 < 2.6 ** 2) & ~intra

    def free_R(self, frac):
        if len(self.fA) < 3:
            return float("nan")
        a = np.abs(sum(p * (np.exp(2j * np.pi * (hr @ frac.T)) @ self.w) for hr, p in zip(self.fHR, self.fph)))
        s = (a * self.fA).sum() / max((a * a).sum(), 1e-12)
        return np.abs(s * a - self.fA).sum() / self.fA.sum()

    def overlaps(self, frac):
        """Number of intermolecular atom pairs closer than CONTACT (nearest lattice image)."""
        d2, intra = self._pairs(frac)
        return int(((d2 < CONTACT ** 2) & ~intra & ~self.exempt).sum())

    def _pairs(self, frac):
        m = self.m
        cop = np.array([frac @ r.T + t for r, t in zip(m.rot, m.tran)])       # op, atom, 3 (not wrapped)
        d = cop[None, :, :, :] - frac[:, None, None, :]                       # a, op, b, 3
        dw = d - np.round(d)
        d2 = np.einsum("aobi,ij,aobj->aob", dw, self.G, dw)
        # same molecule only when the unwrapped vector is the nearest image
        intra = self.intra & (np.abs(d - dw).max(-1) < 1e-6)
        return d2, intra

    def random_state(self, rng):
        best = None
        for _ in range(200):
            st = Search.random_state(self, rng)
            c = self.overlaps(self.coords(st))
            if best is None or c < best[0]:
                best = (c, st)
            if c == 0:
                break
        return best[1]

    def anneal(self, state, rng, moves, T0, T1, s0, s1):
        state = [(t.copy(), Rm.copy(), a.copy()) for t, Rm, a in state]
        x = self.coords(state)
        R = self.R(x); C = self.overlaps(x)
        sc = self.m.sc
        for it in range(moves):
            fr = it / moves
            T = T0 * (T1 / T0) ** fr; s = s0 * (s1 / s0) ** fr
            k = rng.integers(len(state))
            t, Rm, a = state[k]
            kind = rng.integers(3) if len(a) else rng.integers(2)
            if kind == 0:
                new = ((t + s * sc * rng.standard_normal(3)) % 1.0, Rm, a)
            elif kind == 1:
                new = (t, rot_matrix(0.6 * s * rng.standard_normal(3)) @ Rm, a)
            else:
                a2 = a.copy(); a2[rng.integers(len(a))] += 1.5 * s * rng.standard_normal()
                new = (t, Rm, a2)
            old = state[k]; state[k] = new
            x = self.coords(state)
            Cn = self.overlaps(x)
            if Cn > C:
                state[k] = old; continue
            Rn = self.R(x)
            if Cn < C or Rn < R or rng.random() < np.exp((R - Rn) / T):
                R, C = Rn, Cn
            else:
                state[k] = old
        return state, R


def run(bench, cid, cut, starts, rng):
    s = Checked(bench, cid, cut)
    def report(st, R):
        x = s.coords(st)
        return (R, s.free_R(x), s.right(st), s.overlaps(x))
    truth_state = [(f.centre @ s.inv.T, np.eye(3), np.zeros(len(f.tors))) for f in s.frags]
    ts, Rt = s.anneal(truth_state, rng, 300 * s.unknowns, 1e-9, 1e-9, 0.03, 0.005)
    tr = report(ts, Rt)
    out = []
    for _ in range(starts):
        st = s.random_state(rng)
        st, R = s.anneal(st, rng, 5000 * s.unknowns, 0.04, 0.002, 1.0, 0.05)
        st, R = s.anneal(st, rng, 300 * s.unknowns, 1e-9, 1e-9, 0.03, 0.005)
        out.append(report(st, R))
    return s, tr, out


if __name__ == "__main__":
    bench, cid, starts = sys.argv[1], sys.argv[2], int(sys.argv[3])
    rng = np.random.default_rng(int(cid) % 100000 + 7)
    for cut in sys.argv[4:]:
        t0 = time.time()
        s, tr, out = run(bench, cid, cut, starts, rng)
        M = len(s.m.H)
        print(cid, s.m.meta["space_group"].replace(" ", ""), s.n, len(s.frags), s.unknowns, cut, M, "%.2f" % (M / s.unknowns), len(s.fA),
              "| truth %.3f %.3f %.2f %d |" % tr, " ".join("%.3f/%.3f/%.2f/%d" % o for o in out), "| %.0fs" % (time.time() - t0), flush=True)

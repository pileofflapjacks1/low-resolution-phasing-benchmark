"""
Solve a benchmark entry when the molecule is known.

Usage:  python3 molecule_search.py <benchmark folder> ID [starts] [cuts ...] [--ideal]

The asymmetric unit is treated as one or more connected fragments.  Each
fragment keeps its bond lengths, bond angles and ring shapes; what is searched
for is its position (3 numbers), its orientation (3) and the twist about every
rotatable bond.  Simulated annealing fits the measured amplitudes with the
space-group copies generated, starting from a random position, orientation and
random twists.

This is the direct-space approach long used for powder data (for example DASH
and FOX); nothing in the method is new.  NOTE: the fragment geometry is taken
from the published structure, which is the usual shortcut in tests of such
methods and is more favourable than building the molecule from a drawing.
With --ideal the geometry comes instead from ideal/ID.xyz, built from the
chemical diagram by ideal_geometry.py.

Output, one line per cut:
  ID sg atoms fragments unknowns cut reflections rho_molecule | truth R | per start: R/fraction of atoms right
"""
import os
import sys
import time

import numpy as np

from score import read_atoms, score
from build import POLAR
from symmetry_margin import Model, ZNUM

BOND = 1.75   # angstrom, any pair of C, N, O closer than this is bonded


def rot_matrix(v):
    """Rotation matrix from a rotation vector (Rodrigues)."""
    th = np.linalg.norm(v)
    if th < 1e-12:
        return np.eye(3)
    k = v / th
    K = np.array([[0, -k[2], k[1]], [k[2], 0, -k[0]], [-k[1], k[0], 0]])
    return np.eye(3) + np.sin(th) * K + (1 - np.cos(th)) * K @ K


def random_rotation(rng):
    q = rng.standard_normal(4); q /= np.linalg.norm(q)
    a, b, c, d = q
    return np.array([[a*a+b*b-c*c-d*d, 2*(b*c-a*d), 2*(b*d+a*c)],
                     [2*(b*c+a*d), a*a-b*b+c*c-d*d, 2*(c*d-a*b)],
                     [2*(b*d-a*c), 2*(c*d+a*b), a*a-b*b-c*c+d*d]])


class Fragment:
    """Connected set of atoms with its rotatable bonds."""

    def __init__(self, idx, cart, nbrs):
        self.idx = idx                                   # indices into the asymmetric-unit list
        self.centre = cart.mean(0)                       # where the published fragment sits (cartesian)
        self.ref = cart - cart.mean(0)                   # reference coordinates, centred
        loc = {a: k for k, a in enumerate(idx)}
        adj = {loc[a]: [loc[b] for b in nbrs[a] if b in loc] for a in idx}
        self.tors = []                                   # (a, b, atoms on b's side)
        for a in adj:
            for b in adj[a]:
                if a < b:
                    side = self._side(adj, a, b)
                    if side is not None and 1 < len(side) < len(idx) - 1:
                        if len(side) > len(idx) / 2:     # rotate the smaller part
                            other = [k for k in range(len(idx)) if k not in side]
                            self.tors.append((b, a, np.array(other)))
                        else:
                            self.tors.append((a, b, np.array(sorted(side))))

    @staticmethod
    def _side(adj, a, b):
        """Atoms reachable from b without crossing a-b; None if the bond is in a ring."""
        seen, stack = {b}, [b]
        while stack:
            u = stack.pop()
            for v in adj[u]:
                if u == b and v == a:
                    continue
                if v == a:
                    return None
                if v not in seen:
                    seen.add(v); stack.append(v)
        return seen

    def build(self, angles):
        x = self.ref.copy()
        for (a, b, side), ang in zip(self.tors, angles):
            axis = x[b] - x[a]; axis /= np.linalg.norm(axis)
            x[side] = (x[side] - x[b]) @ rot_matrix(axis * ang).T + x[b]
        return x - x.mean(0)


def fragments(m, frac):
    """Split the asymmetric unit into bonded fragments, each assembled as one piece."""
    orth = np.array(m.cell.orth.mat.tolist())
    n = len(frac)
    shifts = np.array([[i, j, k] for i in (-1, 0, 1) for j in (-1, 0, 1) for k in (-1, 0, 1)])
    placed, nbrs, out = {}, {a: set() for a in range(n)}, []
    for start in range(n):
        if start in placed:
            continue
        placed[start] = frac[start]; comp = [start]; stack = [start]
        while stack:
            u = stack.pop()
            for v in range(n):
                best = None
                for r, t in zip(m.rot, m.tran):
                    img = (r @ frac[v] + t) % 1.0
                    d = img + shifts - placed[u]
                    dist = np.linalg.norm(d @ orth.T, axis=1)
                    k = int(np.argmin(dist))
                    if dist[k] < BOND and dist[k] > 0.3 and (best is None or dist[k] < best[0]):
                        best = (dist[k], img + shifts[k])
                if best is not None:
                    if v not in placed:
                        placed[v] = best[1]; comp.append(v); stack.append(v)
                    if v in comp and v != u:
                        nbrs[u].add(v); nbrs[v].add(u)
        out.append(comp)
    return [Fragment(c, np.array([placed[a] for a in c]) @ orth.T, nbrs) for c in out]


class Search:
    def __init__(self, bench, cid, cut, dmax=None, ideal=False):
        self.m = m = Model(bench, cid, cut)
        if dmax is not None:                              # keep only reflections coarser than dmax
            d = np.array([m.cell.calculate_d([int(v) for v in h]) for h in m.H])
            k = d >= dmax
            m.H, m.A = m.H[k], m.A[k]
            m.HR = [m.H @ r for r in m.rot]; m.ph = [np.exp(2j * np.pi * (m.H @ t)) for t in m.tran]
        el, self.truth = read_atoms(os.path.join(bench, "truth", cid + ".xyz"))
        w = np.array([ZNUM[e] for e in el], float)
        self.w = w / np.sqrt((w ** 2).sum())
        self.orth = np.array(m.cell.orth.mat.tolist())
        self.inv = np.linalg.inv(self.orth)
        self.frags = fragments(m, self.truth)
        # 3 numbers for a lone atom, 5 for a pair, otherwise 6 plus the twists; less any free origin direction
        self.unknowns = sum({1: 3, 2: 5}.get(len(f.idx), 6 + len(f.tors)) for f in self.frags) - POLAR.get(m.meta["space_group"], 0)
        self.n = len(self.truth)
        if ideal:                                         # molecule built from its diagram (ideal_geometry.py)
            text = open(os.path.join(bench, "ideal", cid + ".xyz")).read().strip().split("\n\n")
            self.shapes = []
            for block in text:
                rows = [ln.split() for ln in block.splitlines()]
                xyz = np.array([[float(v) for v in r[1:4]] for r in rows]); mol = [r[4] for r in rows]
                for f in self.frags:
                    if len(set(mol[a] for a in f.idx)) != 1:
                        raise ValueError("fragment does not match one built molecule")
                self.shapes.append([xyz[f.idx] - xyz[f.idx].mean(0) for f in self.frags])
            self.use_shape(0)

    def use_shape(self, k):
        """Switch every fragment to the k-th built shape (cycling)."""
        for f, ref in zip(self.frags, self.shapes[k % len(self.shapes)]):
            f.ref = ref

    def coords(self, state):
        frac = np.zeros((self.n, 3))
        for f, (t, Rm, ang) in zip(self.frags, state):
            frac[f.idx] = (f.build(ang) @ Rm.T) @ self.inv.T + t
        return frac

    def R(self, frac):
        m = self.m
        F = sum(p * (np.exp(2j * np.pi * (hr @ frac.T)) @ self.w) for hr, p in zip(m.HR, m.ph))
        return m.R(F)

    def random_state(self, rng):
        return [(rng.random(3), random_rotation(rng), rng.uniform(-np.pi, np.pi, len(f.tors))) for f in self.frags]

    def anneal(self, state, rng, moves, T0, T1, s0, s1):
        state = [(t.copy(), Rm.copy(), a.copy()) for t, Rm, a in state]
        R = self.R(self.coords(state))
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
            Rn = self.R(self.coords(state))
            if Rn < R or rng.random() < np.exp((R - Rn) / T):
                R = Rn
            else:
                state[k] = old
        return state, R

    def right(self, state):
        return score(self.m.truth_cell, self.m.copies(self.coords(state) % 1.0), self.m.cell)


def run(bench, cid, cut, starts, rng, dmax=None, ideal=False):
    s = Search(bench, cid, "2.5" if dmax else cut, dmax)
    # the published structure expressed in the model, then refined locally
    truth_state = [(f.centre @ s.inv.T, np.eye(3), np.zeros(len(f.tors))) for f in s.frags]
    ts, Rt = s.anneal(truth_state, rng, 300 * s.unknowns, 1e-9, 1e-9, 0.03, 0.005)
    ft = s.right(ts)
    if ideal:                                             # search with the built molecule instead
        s = Search(bench, cid, "2.5" if dmax else cut, dmax, ideal=True)
    out = []
    for k in range(starts):
        if ideal:
            s.use_shape(k)
        st = s.random_state(rng)
        st, R = s.anneal(st, rng, 5000 * s.unknowns, 0.04, 0.002, 1.0, 0.05)
        st, R = s.anneal(st, rng, 300 * s.unknowns, 1e-9, 1e-9, 0.03, 0.005)
        out.append((R, s.right(st)))
    return s, Rt, ft, out


if __name__ == "__main__":
    bench, cid = sys.argv[1], sys.argv[2]
    ideal = "--ideal" in sys.argv                      # use ideal/ID.xyz instead of the published shape
    args = [a for a in sys.argv if a != "--ideal"]
    starts = int(args[3]) if len(args) > 3 else 4
    cuts = args[4:] or ["3.0", "2.5", "2.0", "1.7"]
    rng = np.random.default_rng(int(cid) % 100000)
    for cut in cuts:
        t0 = time.time()
        s, Rt, ft, out = run(bench, cid, cut, starts, rng, dmax=float(cut) if float(cut) > 2.5 else None, ideal=ideal)
        M = len(s.m.H)
        print(cid, s.m.meta["space_group"].replace(" ", ""), s.n, len(s.frags), s.unknowns, cut, M, "%.2f" % (M / s.unknowns),
              "| truth %.3f %.2f |" % (Rt, ft), " ".join("%.3f/%.2f" % o for o in out), "| %.0fs" % (time.time() - t0), flush=True)

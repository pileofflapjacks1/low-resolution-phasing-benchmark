"""
A search steered by held-back data.

Usage:  python3 experiments/cv_steered_search.py <benchmark folder> ID cut free|fit [generations]

A population of 16 free-atom structures (symmetry imposed) is evolved.  In each
generation the reflections inside the cut are split afresh: four fifths are
fitted by a short anneal, one fifth is held back.  The four structures that
rank best are kept and each gives four children, made by replacing 30% of its
atoms with random positions and annealing again on the next split.
  free: rank by R on the held-back fifth  (the test)
  fit : rank by R on the fitted four fifths (the control)
Nothing beyond the cut is used and the published structure is used only for
scoring the output.

Output, one line per generation:
  ID n cut mode generation | best ranking value | atoms right of the best | most atoms right in the population | held-back R of the best
"""
import os, sys, time
import numpy as np
sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
from score import read_atoms
from symmetry_margin import Model, ZNUM, TAU

POP, KEEP, SHARE = 16, 4, 0.3
bench, cid, cut, mode = sys.argv[1:5]
gens = int(sys.argv[5]) if len(sys.argv) > 5 else 10
rng = np.random.default_rng(int(cid) % 100000 + (53 if mode == "free" else 59))
m = Model(bench, cid, cut)
H, A = m.H.copy(), m.A.copy()
el, tp = read_atoms(os.path.join(bench, "truth", cid + ".xyz"))
w = np.array([ZNUM[e] for e in el], float); w /= np.sqrt((w ** 2).sum())
n = len(tp)


def split():
    k = rng.permutation(len(A)) % 5 != 0
    m.H, m.A = H[k], A[k]
    m.HR = [m.H @ r for r in m.rot]; m.ph = [np.exp(TAU * (m.H @ t)) for t in m.tran]
    return H[~k], A[~k]


def free_R(pos, ws, fH, fA):
    a = np.abs(sum(np.exp(TAU * (fH @ t)) * (np.exp(TAU * ((fH @ r) @ pos.T)) @ ws) for r, t in zip(m.rot, m.tran)))
    s = (a * fA).sum() / max((a * a).sum(), 1e-12)
    return np.abs(s * a - fA).sum() / fA.sum()


def fit(pos, ws, moves):
    pos, R = m.anneal(pos, ws, rng, moves * n, 0.02, 0.001, 0.3, 0.03)
    return m.anneal(pos, ws, rng, 300 * n, 1e-9, 1e-9, 0.03, 0.01)


def mutate(pos):
    """Replace a share of the atoms by random positions that do not clash."""
    pos = pos.copy()
    for j in rng.permutation(n)[:max(1, int(round(SHARE * n)))]:
        others = np.delete(pos, j, axis=0)
        for _ in range(200):
            x = rng.random(3)
            if not m.clash(x, m.copies(others), j):
                pos[j] = x; break
    return pos


fH, fA = split()
pop = []
for _ in range(POP):
    ws = w[rng.permutation(n)]
    pos, R = fit(m.random_start(n, rng), ws, 3000)
    pop.append((pos, ws, R, free_R(pos, ws, fH, fA)))
t0 = time.time()
for g in range(gens + 1):
    key = 3 if mode == "free" else 2
    pop.sort(key=lambda p: p[key])
    right = [m.right(p[0]) for p in pop]
    print(cid, n, cut, mode, g, "| %.3f | %.2f | %.2f | %.3f | %.0fs" % (pop[0][key], right[0], max(right), pop[0][3], time.time() - t0), flush=True)
    if g == gens:
        break
    parents = pop[:KEEP]
    fH, fA = split()                       # new split: parents are refitted and rescored too
    new = []
    for pos, ws, _, _ in parents:
        p2, R = fit(pos, ws, 300)
        new.append((p2, ws, R, free_R(p2, ws, fH, fA)))
        for _ in range(POP // KEEP - 1):
            c, R = fit(mutate(pos), ws, 1500)
            new.append((c, ws, R, free_R(c, ws, fH, fA)))
    pop = new

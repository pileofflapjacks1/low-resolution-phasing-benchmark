"""
Do truncated data single out the true structure?  Direct atom-space search
(simulated annealing of K point atoms, no two closer than 1.1 A, P1, formula
weights) against the measured |E| to d_obs, compared with the same model built
from the published coordinates and locally refined.

Usage: python3 uniqueness_check.py ID d_obs n_random_starts
"""
import os, sys
ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, os.path.join(ROOT, "solver"))

import time
import numpy as np
from real_data_test import read_cif, read_hkl, recip_metric, Problem, align, Z, TAU

folder = os.path.join(ROOT, "data", "cod_first5")
cid, dobs, nstart = sys.argv[1], float(sys.argv[2]), int(sys.argv[3])
cell, sg, el, xyz, occ = read_cif(f"{folder}/{cid}.cif"); I = read_hkl(f"{folder}/{cid}.hkl")
hv = np.array([e != "H" for e in el]); K = int(hv.sum()); zz = np.array([Z[e] for e in el]) * occ
G, Gs = recip_metric(cell)
Icut = {h: v for h, v in I.items() if np.sqrt(np.array(h) @ Gs @ np.array(h)) <= 1 / dobs + 1e-9}
p = Problem(cell, Icut, dobs)
m = p.obs.copy()
H = p.D[m]; A = p.E[m]
Ftrue = np.exp(TAU * p.D @ xyz.T) @ zz
RMIN = 1.1


def Rfac(F):
    a = np.abs(F)
    s = (a * A).sum() / (a * a).sum()
    return np.abs(s * a - A).sum() / A.sum()


def too_close(x, pos, j):
    d = (pos - x + 0.5) % 1 - 0.5
    d2 = np.einsum("ai,ij,aj->a", d, G, d)
    d2[j] = 9.0
    return d2.min() < RMIN * RMIN


def anneal(pos, w, rng, moves, T0, T1, step0, step1):
    pos = pos.copy()
    V = np.exp(TAU * H @ pos.T) * w
    F = V.sum(1); R = Rfac(F)
    sc = 1.0 / np.sqrt(np.diag(G))                 # 1 A in fractional units per axis
    for it in range(moves):
        f = it / moves
        T = T0 * (T1 / T0) ** f; step = step0 * (step1 / step0) ** f
        j = rng.integers(K)
        x = (pos[j] + step * sc * rng.standard_normal(3)) % 1.0
        if too_close(x, pos, j):
            continue
        v = np.exp(TAU * H @ x) * w[j]
        Fn = F - V[:, j] + v; Rn = Rfac(Fn)
        if Rn < R or (T > 0 and rng.random() < np.exp((R - Rn) / T)):
            pos[j] = x; V[:, j] = v; F = Fn; R = Rn
    return pos, R


def err(pos, w):
    Fm = np.exp(TAU * p.D @ pos.T) @ w
    return align(p, Fm, Ftrue, p.obs)


rng = np.random.default_rng(0)
tp = xyz[hv]; tw = zz[hv]; tw = tw / np.sqrt((tw ** 2).sum())
R0 = Rfac(np.exp(TAU * H @ tp.T) @ tw)
tp2, R1 = anneal(tp, tw, rng, 30000, 1e-9, 1e-9, 0.05, 0.01)
print(f"COD {cid} at {dobs} A: {int(m.sum())//2} unique reflections, {3*K} coordinates in P1")
print(f"  published structure as point atoms: R={R0:.3f}; after local refinement R={R1:.3f}, phase err {err(tp2, tw):.0f} deg", flush=True)
ws = np.sort(tw)[::-1]
res = []
t0 = time.time()
for s in range(nstart):
    pos = []
    while len(pos) < K:
        x = rng.random(3)
        if not pos or not too_close(x, np.array(pos), -1 % max(len(pos), 1)) or len(pos) == 1 and np.linalg.norm(((np.array(pos[0]) - x + .5) % 1 - .5) @ np.linalg.cholesky(G)) > RMIN:
            pos.append(x)
    pos = np.array(pos)
    w = ws[rng.permutation(K)]
    pos, R = anneal(pos, w, rng, 250000, 0.03, 0.001, 0.6, 0.03)
    pos, R = anneal(pos, w, rng, 20000, 1e-9, 1e-9, 0.03, 0.01)
    res.append((R, err(pos, w)))
    print(f"  random start {s}: final R={R:.3f}, phase err {res[-1][1]:.0f} deg ({time.time()-t0:.0f}s)", flush=True)
better = sum(r <= R1 for r, e in res if e > 30)
print(f"  wrong structures (err > 30 deg) fitting at least as well as the refined true structure: {better} of {nstart}")

"""
Stronger search with the molecule known: replica exchange, or simply more starts.

Usage:  python3 molecule_search_strong.py <benchmark folder> ID cut exchange|starts [budget]

"starts"   : <budget> independent annealing runs (default 12), as in molecule_search.py.
"exchange" : eight copies at fixed temperatures that swap states, with the same
             total number of moves as <budget> annealing runs.
Prints: ID sg unknowns cut method | truth R | best R / fraction of atoms right | seconds
"""
import sys
import time

import numpy as np

from molecule_search import Search


def many_starts(s, rng, budget):
    out = []
    for _ in range(budget):
        st = s.random_state(rng)
        st, R = s.anneal(st, rng, 5000 * s.unknowns, 0.04, 0.002, 1.0, 0.05)
        st, R = s.anneal(st, rng, 300 * s.unknowns, 1e-9, 1e-9, 0.03, 0.005)
        out.append((R, s.right(st)))
    return min(out)


def exchange(s, rng, budget, nrep=8):
    Ts = np.geomspace(0.004, 0.05, nrep)
    steps = np.geomspace(0.08, 0.8, nrep)
    per = 30 * s.unknowns
    sweeps = budget * 5000 * s.unknowns // (nrep * per)
    reps = [s.random_state(rng) for _ in Ts]
    Rs = [0.0] * nrep
    best = (9.0, None)
    for sw in range(sweeps):
        for k in range(nrep):
            reps[k], Rs[k] = s.anneal(reps[k], rng, per, Ts[k], Ts[k], steps[k], steps[k])
        for k in range(sw % 2, nrep - 1, 2):
            if rng.random() < np.exp(min(0.0, (Rs[k] - Rs[k + 1]) * (1 / Ts[k] - 1 / Ts[k + 1]))):
                reps[k], reps[k + 1] = reps[k + 1], reps[k]
                Rs[k], Rs[k + 1] = Rs[k + 1], Rs[k]
        if Rs[0] < best[0]:
            best = (Rs[0], [(t.copy(), Rm.copy(), a.copy()) for t, Rm, a in reps[0]])
    st, R = s.anneal(best[1], rng, 300 * s.unknowns, 1e-9, 1e-9, 0.03, 0.005)
    return R, s.right(st)


if __name__ == "__main__":
    bench, cid, cut, method = sys.argv[1:5]
    budget = int(sys.argv[5]) if len(sys.argv) > 5 else 12
    rng = np.random.default_rng(int(cid) % 100000 + 17)
    s = Search(bench, cid, "2.5" if float(cut) > 2.5 else cut, float(cut) if float(cut) > 2.5 else None)
    truth = [(f.centre @ s.inv.T, np.eye(3), np.zeros(len(f.tors))) for f in s.frags]
    _, Rt = s.anneal(truth, rng, 300 * s.unknowns, 1e-9, 1e-9, 0.03, 0.005)
    t0 = time.time()
    R, fr = (exchange if method == "exchange" else many_starts)(s, rng, budget)
    print(cid, s.m.meta["space_group"].replace(" ", ""), s.unknowns, cut, method, "| truth %.3f | %.3f/%.2f | %.0fs" % (Rt, R, fr, time.time() - t0), flush=True)

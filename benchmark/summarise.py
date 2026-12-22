"""
Tables for the benchmark: what is in it, and how a set of results scores.

Usage:  python3 summarise.py <benchmark folder> [<results all.txt> [<control all.txt>]]

A results file has one line per entry:  ID cut:fraction cut:fraction ...
(the format written by baseline_charge_flipping.py; a trailing * is ignored).
"""
import glob
import json
import os
import sys

import numpy as np

SOLVED = 0.8
BINS = [(0, 1.5), (1.5, 2), (2, 3), (3, 4), (4, 6), (6, 10), (10, 1e9)]


def load(path):
    out = {}
    for ln in open(path):
        f = ln.split()
        if len(f) > 1:
            out[f[0]] = {c.split(":")[0]: float(c.split(":")[1].rstrip("*")) for c in f[1:]}
    return out


def table(metas, res, title):
    print("\n" + title)
    cuts = list(next(iter(metas.values()))["cuts"])
    print("by resolution cut:   cut | entries | solved | median fraction of atoms found")
    for c in cuts:
        v = [res[i][c] for i in metas if i in res and c in res[i]]
        if v:
            print("  %4s A | %4d | %4d (%2.0f%%) | %.2f" % (c, len(v), sum(x >= SOLVED for x in v), 100 * np.mean([x >= SOLVED for x in v]), np.median(v)))
    print("by information (reflections per coordinate, symmetry used), low-resolution cuts only:")
    for lo, hi in BINS:
        v = [res[i][c] for i, m in metas.items() if i in res for c in cuts
             if c != "0.8" and c in res[i] and lo <= m["cuts"][c]["rho"] < hi]
        if v:
            print("  rho %4.1f-%-5s | %4d cases | solved %4d (%2.0f%%)" % (lo, "up" if hi > 1e8 else "%.1f" % hi, len(v), sum(x >= SOLVED for x in v), 100 * np.mean([x >= SOLVED for x in v])))


if __name__ == "__main__":
    bench = sys.argv[1]
    metas = {os.path.basename(os.path.dirname(p)): json.load(open(p)) for p in sorted(glob.glob(os.path.join(bench, "entries", "*", "meta.json")))}
    print("entries:", len(metas))
    groups = {}
    for m in metas.values():
        groups.setdefault(m["space_group"], []).append(m)
    print("space group | entries | atoms to find (median, range) | atoms in cell (median)")
    for g, ms in sorted(groups.items(), key=lambda kv: -len(kv[1])):
        a = [m["non_h_atoms_in_asymmetric_unit"] for m in ms]
        print("  %-12s | %4d | %3.0f (%d-%d) | %3.0f" % (g, len(ms), np.median(a), min(a), max(a), np.median([m["non_h_atoms_in_cell"] for m in ms])))
    print("cut | median reflections | median rho (symmetry used) | median rho (symmetry ignored) | median budget | entries with rho < 1.6")
    for c in next(iter(metas.values()))["cuts"]:
        v = [m["cuts"][c] for m in metas.values()]
        print("  %4s A | %5.0f | %5.2f | %5.2f | %.3f | %d" % (c, np.median([x["reflections"] for x in v]), np.median([x["rho"] for x in v]),
                                                              np.median([x["rho_without_symmetry"] for x in v]), np.median([x["budget"] for x in v]),
                                                              sum(x["rho"] < 1.6 for x in v)))
    if len(sys.argv) > 2:
        table(metas, load(sys.argv[2]), "RESULTS on the real data: " + sys.argv[2])
    if len(sys.argv) > 3:
        table(metas, load(sys.argv[3]), "NO-DATA CONTROL (shuffled intensities): " + sys.argv[3])

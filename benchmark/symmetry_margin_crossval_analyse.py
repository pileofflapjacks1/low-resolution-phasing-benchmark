"""Tabulate symmetry_margin_crossval.py output.  Usage: python3 symmetry_margin_crossval_analyse.py results/symmetry_margin_crossval_raw.txt"""
import sys
from collections import defaultdict
import numpy as np

folds = defaultdict(list)
for ln in open(sys.argv[1]):
    p = ln.split('|'); h = p[0].split(); t = p[1].split()
    st = [tuple(float(v) for v in s.split('/')) for s in p[2].split()]
    folds[h[0]].append(dict(sg=h[1], held=int(h[6]), rho=float(h[7]), Rt=float(t[1]), Ft=float(t[2]), st=[s for s in st if s[2] < 0.5]))
allf = [f for fs in folds.values() for f in fs]
W = [s for f in allf for s in f['st']]
print(len(folds), "structures,", len(allf), "folds,", len(W), "wrong end points; median reflections held back per fold", np.median([f['held'] for f in allf]))
print("per fold: wrong fits the fitted part as well as the truth in", sum(any(s[0] <= f['Rt'] for s in f['st']) for f in allf), "of", len(allf))
print("per fold: some wrong end point has free R <= truth's in", sum(any(s[1] <= f['Ft'] for s in f['st']) for f in allf), "of", len(allf))
print("per end point: wrong free R <= truth's in", sum(s[1] <= f['Ft'] for f in allf for s in f['st']), "of", len(W))
print("median free R: truth %.3f, wrong %.3f; truth 90th percentile %.3f, wrong 10th percentile %.3f" % (
    np.median([f['Ft'] for f in allf]), np.median([s[1] for s in W]), np.percentile([f['Ft'] for f in allf], 90), np.percentile([s[1] for s in W], 10)))
# per structure: free R averaged over the five folds (every reflection held back once);
# for the wrong side, each fold contributes the end point that fitted its four parts best
tm = []; wm = []; cen = []
for cid, fs in folds.items():
    tm.append(np.mean([f['Ft'] for f in fs])); wm.append(np.mean([min(f['st'], key=lambda s: s[0])[1] for f in fs]))
    cen.append(fs[0]['sg'] in ("P-1", "C12/c1") or "/" in fs[0]['sg'])
tm, wm, cen = np.array(tm), np.array(wm), np.array(cen)
print("per structure, five-fold free R: truth median %.3f (max %.3f); best-fitting wrong median %.3f (min %.3f); truth lower in %d of %d" % (
    np.median(tm), tm.max(), np.median(wm), wm.min(), (tm < wm).sum(), len(tm)))
for c, name in ((False, "no centre"), (True, "centre")):
    k = cen == c
    print("  %-9s: truth %.3f (max %.3f), wrong %.3f (min %.3f), truth lower in %d of %d" % (name, np.median(tm[k]), tm[k].max(), np.median(wm[k]), wm[k].min(), (tm[k] < wm[k]).sum(), k.sum()))
for thr in (0.3, 0.35, 0.4, 0.45):
    print("  threshold %.2f on five-fold free R: truth below in %d of %d, wrong below in %d of %d" % (thr, (tm < thr).sum(), len(tm), (wm < thr).sum(), len(wm)))

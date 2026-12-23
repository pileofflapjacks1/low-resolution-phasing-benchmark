"""Tabulate molecule_search_crossval.py output.  Usage: python3 molecule_search_crossval_analyse.py results/molecule_search_crossval_raw.txt

Each fold gives three search results.  Right: at least 80% of atoms right; wrong: under 50%.
"""
import sys
import numpy as np

folds = []
for ln in open(sys.argv[1]):
    p = ln.split('|'); h = p[0].split(); t = p[1].split()
    st = [tuple(float(v) for v in s.split('/')) for s in p[2].split()]
    folds.append(dict(id=h[0], unk=int(h[4]), held=int(h[8]), Rt=float(t[1]), Ft=float(t[2]), st=st))
S = [s for f in folds for s in f['st']]
right = [s for s in S if s[2] >= 0.8]; wrong = [s for s in S if s[2] < 0.5]
print(len(set(f['id'] for f in folds)), "structures,", len(folds), "folds,", len(S), "search results:", len(right), "right,", len(wrong), "wrong; median reflections held back", np.median([f['held'] for f in folds]))
q = lambda v: "median %.3f, 10th to 90th percentile %.3f to %.3f" % (np.nanmedian(v), np.nanpercentile(v, 10), np.nanpercentile(v, 90))
print("free R, refined published structure:", q([f['Ft'] for f in folds]))
print("free R, right search results:       ", q([s[1] for s in right]))
print("free R, wrong search results:       ", q([s[1] for s in wrong]))
print("fitted R, right search results:     ", q([s[0] for s in right]))
print("fitted R, wrong search results:     ", q([s[0] for s in wrong]))
for thr in (0.25, 0.30, 0.35, 0.40):
    print("free R below %.2f: %d of %d right, %d of %d wrong" % (thr, sum(s[1] < thr for s in right), len(right), sum(s[1] < thr for s in wrong), len(wrong)))
for thr in (0.10, 0.15, 0.20):
    print("fitted R below %.2f: %d of %d right, %d of %d wrong" % (thr, sum(s[0] < thr for s in right), len(right), sum(s[0] < thr for s in wrong), len(wrong)))
# selection within a fold: which start would each rule pick?
mixed = [f for f in folds if any(s[2] >= 0.8 for s in f['st'])]
print("folds where some start is right:", len(mixed), "; lowest fitted R is right in", sum(min(f['st'], key=lambda s: s[0])[2] >= 0.8 for f in mixed),
      "; lowest free R is right in", sum(min(f['st'], key=lambda s: s[1])[2] >= 0.8 for f in mixed))
none = [f for f in folds if not any(s[2] >= 0.8 for s in f['st'])]
print("folds where no start is right:", len(none), "; wrong fits as well as truth on fitted data in", sum(any(s[0] <= f['Rt'] for s in f['st']) for f in none),
      "; on held-back data in", sum(any(s[1] <= f['Ft'] for s in f['st'] if s[2] < 0.5) for f in none))
# ranking quality over all results (area under the curve for telling right from wrong)
def auc(a, b):
    a, b = np.array(a), np.array(b)
    return ((a[:, None] < b[None, :]).sum() + 0.5 * (a[:, None] == b[None, :]).sum()) / (len(a) * len(b))
print("area under the curve, right versus wrong: fitted R %.3f, free R %.3f" % (auc([s[0] for s in right], [s[0] for s in wrong]), auc([s[1] for s in right], [s[1] for s in wrong])))

"""Tabulate molecule_search_checked.py output.  Usage: python3 molecule_search_checked_analyse.py results/molecule_search_checked_raw.txt

A start is wrong when under half its atoms are right and it has no overlaps;
it "fits as well" when its R on the fitted reflections is at or below that of
the refined published structure; "also on held-back data" when its R on the
held-back shell is too.
"""
import sys
import numpy as np

rows = []
for ln in open(sys.argv[1]):
    p = ln.split('|'); h = p[0].split(); t = p[1].split()
    if int(h[6]) < 5:
        continue
    st = [tuple(float(v) for v in s.split('/')) for s in p[2].split()]
    rows.append(dict(cut=h[5], M=int(h[6]), rho=float(h[7]), nf=int(h[8]), Rt=float(t[1]), Ft=float(t[2]), st=st))
print(len(rows), "cases")
print("rho | cases | median reflections | wrong fits as well | also on held-back data | solved | median R, free R: truth | best wrong")
for a, b in [(0, 1.2), (1.2, 1.6), (1.6, 2.1), (2.1, 99)]:
    rs = [r for r in rows if a <= r['rho'] < b]
    amb = ambf = sol = 0; tR = []; tF = []; wR = []; wF = []
    for r in rs:
        W = [s for s in r['st'] if s[2] < 0.5 and s[3] == 0]
        sol += any(s[2] >= 0.8 for s in r['st'])
        tR.append(r['Rt']); tF.append(r['Ft'])
        if W:
            bw = min(W, key=lambda s: s[0]); wR.append(bw[0]); wF.append(bw[1])
            am = [s for s in W if s[0] <= r['Rt']]
            amb += bool(am); ambf += any(s[1] <= r['Ft'] for s in am)
    print("%.1f-%.1f | %d | %d | %d | %d | %d | %.3f %.3f | %.3f %.3f" % (a, b, len(rs), np.median([r['M'] for r in rs]), amb, ambf, sol,
          np.median(tR), np.nanmedian(tF), np.median(wR), np.nanmedian(wF)))

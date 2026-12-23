"""Tabulate symmetry_margin_checked.py output.  Usage: python3 symmetry_margin_checked_analyse.py results/symmetry_margin_checked_raw.txt

A start is wrong when under half its atoms are right.  It "fits as well" when
its R on the fitted reflections is at or below that of the refined published
structure; "also on held-back data" when its R on the held-back shell is too.
"""
import sys
import numpy as np

rows = []
for ln in open(sys.argv[1]):
    p = ln.split('|'); h = p[0].split(); t = p[1].split()
    st = [tuple(float(v) for v in s.split('/')) for s in p[2].split()]
    rows.append(dict(sg=h[1], M=int(h[4]), rho=float(h[5]), nf=int(h[6]), Rt=float(t[1]), Ft=float(t[2]), st=st,
                     centro=h[1] in ("P-1", "C12/c1") or "/" in h[1]))
print(len(rows), "cases,", sum(len(r['st']) for r in rows), "starts; truth reached in", sum(s[2] >= 0.8 for r in rows for s in r['st']), "starts")


def table(name, rs):
    if not rs:
        return
    amb = ambf = anyf = 0; tR = []; tF = []; wR = []; wF = []; allF = []
    for r in rs:
        W = [s for s in r['st'] if s[2] < 0.5]
        tR.append(r['Rt']); tF.append(r['Ft'])
        if W:
            bw = min(W, key=lambda s: s[0]); wR.append(bw[0]); wF.append(bw[1]); allF += [s[1] for s in W]
            am = [s for s in W if s[0] <= r['Rt']]
            amb += bool(am); ambf += any(s[1] <= r['Ft'] for s in am); anyf += any(s[1] <= r['Ft'] for s in W)
    print("%-22s | %2d | %3d | %3d | %2d | %2d | %2d | %.3f %.3f | %.3f %.3f | %.3f" % (name, len(rs), np.median([r['M'] for r in rs]), np.median([r['nf'] for r in rs]),
          amb, ambf, anyf, np.median(tR), np.median(tF), np.median(wR), np.median(wF), np.min(allF)))


print("group | cases | median reflections | held back | wrong fits as well | also on held-back data | any wrong start as good on held-back | median R, free R: truth | best wrong | lowest wrong free R")
for a, b in [(0, 1.0), (1.0, 1.2), (1.2, 1.6), (1.6, 9)]:
    table("rho %.1f-%.1f" % (a, b), [r for r in rows if a <= r['rho'] < b])
for c in (False, True):
    for a, b in [(0, 1.2), (1.2, 1.6), (1.6, 9)]:
        table("%s rho %.1f-%.1f" % ("centro" if c else "acentric", a, b), [r for r in rows if r['centro'] == c and a <= r['rho'] < b])
table("all", rows)

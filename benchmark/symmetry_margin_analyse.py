"""
Tables from symmetry_margin.py output.  Usage: python3 symmetry_margin_analyse.py <raw output file, or a folder of them>
A search result is "wrong" when under half of the atoms are right, "truth" when at least 80 % are.
"""
import glob, os, sys
import numpy as np

rows = []
for f in ([sys.argv[1]] if os.path.isfile(sys.argv[1]) else sorted(glob.glob(os.path.join(sys.argv[1], "*.txt")))):
    for ln in open(f):
        p = ln.split("|")
        if len(p) < 4:
            continue
        a = p[0].split(); t = p[1].split()
        res = [tuple(float(v) for v in x.split("/")) for x in p[2].split()]
        rows.append(dict(id=a[0], sg=a[1], n=int(a[2]), cut=a[3], M=int(a[4]), rho=float(a[5]), Rt=float(t[1]), res=res))
print("cases:", len(rows), " structures:", len(set(r["id"] for r in rows)))
law = lambda rho: 0.54 * np.exp(-3.57 / rho)


def table(key, groups):
    print("%-12s | cases | search found truth | wrong fits at least as well as truth | median truth R | median best wrong R | median gap | law" % key)
    for name, sel in groups:
        c = [r for r in rows if sel(r)]
        if not c:
            continue
        wrong = [min([R for R, fr in r["res"] if fr < 0.5], default=None) for r in c]
        found = sum(any(fr >= 0.8 for R, fr in r["res"]) for r in c)
        pairs = [(r, w) for r, w in zip(c, wrong) if w is not None]
        beat = sum(w <= r["Rt"] for r, w in pairs)
        print("%-12s | %3d | %3d | %3d of %3d (%2.0f%%) | %.3f | %.3f | %+.3f | %.3f" % (
            name, len(c), found, beat, len(pairs), 100 * beat / max(len(pairs), 1), np.median([r["Rt"] for r in c]),
            np.median([w for r, w in pairs]), np.median([w - r["Rt"] for r, w in pairs]), np.median([law(r["rho"]) for r in c])))


table("rho", [("%.1f-%.1f" % (lo, hi), (lambda r, lo=lo, hi=hi: lo <= r["rho"] < hi)) for lo, hi in [(0, 1.2), (1.2, 1.6), (1.6, 2.1), (2.1, 3), (3, 4), (4, 6), (6, 99)]])
print()
table("cut", [(c + " A", (lambda r, c=c: r["cut"] == c)) for c in ["2.5", "2.0", "1.7"]])
print()
table("group, <1.6", [(g, (lambda r, g=g: r["sg"].startswith(g) and r["rho"] < 1.6)) for g in ["P-1", "P121/", "C12/c1", "P1211", "P212121"]])
print()
table("group, >=1.6", [(g, (lambda r, g=g: r["sg"].startswith(g) and r["rho"] >= 1.6)) for g in ["P-1", "P121/", "C12/c1", "P1211", "P212121"]])

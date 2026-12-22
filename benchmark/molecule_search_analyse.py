"""
Tables from molecule_search.py output.  Usage: python3 molecule_search_analyse.py <raw output file, or a folder of them>
"Solved" = the start with the lowest R has at least 80 % of atoms right (a blind pick).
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
        res = sorted(tuple(float(v) for v in x.split("/")) for x in p[2].split())
        rows.append(dict(id=a[0], sg=a[1], n=int(a[2]), nf=int(a[3]), unk=int(a[4]), cut=a[5], M=int(a[6]), rho=float(a[7]), Rt=float(t[1]), res=res))
rows = [r for r in rows if r["M"] >= 5]   # too few reflections to mean anything
print("cases:", len(rows), " structures:", len(set(r["id"] for r in rows)))
print("unknowns per structure: median %.0f (range %d-%d); free-atom coordinates: median %.0f" % (
    np.median([r["unk"] for r in rows]), min(r["unk"] for r in rows), max(r["unk"] for r in rows), np.median([3 * r["n"] for r in rows])))
law = lambda rho: 0.54 * np.exp(-3.57 / rho)


def table(key, groups):
    print("%-10s | cases | solved (lowest-R start right) | any start right | wrong fits at least as well as truth | median truth R | median best wrong R | law" % key)
    for name, sel in groups:
        c = [r for r in rows if sel(r)]
        if not c:
            continue
        solved = sum(r["res"][0][1] >= 0.8 for r in c)
        anyr = sum(any(fr >= 0.8 for R, fr in r["res"]) for r in c)
        wrong = [(r, min([R for R, fr in r["res"] if fr < 0.5], default=None)) for r in c]
        pairs = [(r, w) for r, w in wrong if w is not None]
        beat = sum(w <= r["Rt"] for r, w in pairs)
        print("%-10s | %3d | %3d (%2.0f%%) | %3d (%2.0f%%) | %3d of %3d | %.3f | %s | %.3f" % (
            name, len(c), solved, 100 * solved / len(c), anyr, 100 * anyr / len(c), beat, len(pairs),
            np.median([r["Rt"] for r in c]), "%.3f" % np.median([w for r, w in pairs]) if pairs else "  -  ", np.median([law(r["rho"]) for r in c])))


table("cut", [(c + " A", (lambda r, c=c: r["cut"] == c)) for c in ["4.0", "3.0", "2.5", "2.0", "1.7"]])
print()
table("rho_mol", [("%.1f-%.1f" % (lo, hi), (lambda r, lo=lo, hi=hi: lo <= r["rho"] < hi)) for lo, hi in [(0, 1.2), (1.2, 1.6), (1.6, 2.1), (2.1, 3), (3, 4), (4, 6), (6, 10), (10, 999)]])
print()
table("unknowns", [("%d-%d" % (lo, hi - 1), (lambda r, lo=lo, hi=hi: lo <= r["unk"] < hi and r["cut"] in ("2.5", "2.0"))) for lo, hi in [(5, 8), (8, 11), (11, 15), (15, 40)]])
print("(last table: 2.5 and 2.0 A cuts only)")

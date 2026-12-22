"""
Compare two predictors on the molecule-known cases already run:
  rho      = unique reflections per unknown (this work), and
  eLLG/dof = expected log-likelihood gain per degree of freedom, after
             Oeffner et al., Acta Cryst. D74, 245 (2018), whose rule of thumb
             is that an LLG of ten per degree of freedom gives a confident
             molecular-replacement solution.

Usage:  python3 ellg_compare.py <benchmark folder> <molecule_search raw output> [more raw outputs]

How the eLLG is computed here (assumptions, not taken from a program):
  * per acentric reflection, the exact expectation of their eq. (2): the mutual
    information between observed and calculated normalised amplitudes with
    correlation sigma_A (their eq. 3, sigma_A^4/2, is its small-signal limit);
  * per centric reflection, the same integral with the centric distributions
    (our extension; the paper states only the acentric case);
  * sigma_A = sqrt(f_m) * exp(-(2 pi^2/3) * dm^2 / d^2) (their eq. 6 without
    the solvent term), f_m = 0.97 (non-hydrogen share of the scattering),
    dm = 0.2 A (thermal motion and model error), D_obs = 1.
"""
import json
import os
import sys

import gemmi
import numpy as np

FM, DM = 0.97, 0.2


def log_i0(x):
    x = np.asarray(x, float)
    out = np.empty_like(x)
    small = x < 500
    out[small] = np.log(np.i0(x[small]))
    out[~small] = x[~small] - 0.5 * np.log(2 * np.pi * x[~small])
    return out


def info(sig, centric, n=600, top=6.0):
    """Expected LLGI of one reflection (nats)."""
    e = (np.arange(n) + 0.5) * top / n
    de = top / n
    Ee, Ec = np.meshgrid(e, e, indexing="ij")
    v = 1 - sig * sig
    if centric:
        lp_cond = 0.5 * np.log(2 / (np.pi * v)) - (Ee ** 2 + sig ** 2 * Ec ** 2) / (2 * v) + np.logaddexp(sig * Ee * Ec / v, -sig * Ee * Ec / v) - np.log(2)
        lp_e = 0.5 * np.log(2 / np.pi) - Ee ** 2 / 2
        lp_c = 0.5 * np.log(2 / np.pi) - Ec ** 2 / 2
    else:
        lp_cond = np.log(2 * Ee / v) - (Ee ** 2 + sig ** 2 * Ec ** 2) / v + log_i0(2 * sig * Ee * Ec / v)
        lp_e = np.log(2 * Ee) - Ee ** 2
        lp_c = np.log(2 * Ec) - Ec ** 2
    return float((np.exp(lp_cond + lp_c) * (lp_cond - lp_e)).sum() * de * de)


_tab = {}


def info_fast(sig, centric):
    key = (round(sig, 3), centric)
    if key not in _tab:
        _tab[key] = info(key[0], centric)
    return _tab[key]


def ellg(bench, cid, cut):
    meta = json.load(open(os.path.join(bench, "entries", cid, "meta.json")))
    sg = gemmi.SpaceGroup(meta["space_group"]); cell = gemmi.UnitCell(*meta["cell"])
    ops = sg.operations()
    name = "2.5" if float(cut) > 2.5 else cut
    tot = 0.0
    for ln in open(os.path.join(bench, "entries", cid, "d%s.hkl" % name)):
        h = [int(v) for v in ln.split()[:3]]
        d = cell.calculate_d(h)
        if d < float(cut):
            continue
        sig = np.sqrt(FM) * np.exp(-(2 * np.pi ** 2 / 3) * DM ** 2 / d ** 2)
        tot += info_fast(sig, ops.is_reflection_centric(h))
    return tot


def auc(score, label):
    """Probability that a positive case has a higher score than a negative one."""
    s, l = np.asarray(score, float), np.asarray(label, bool)
    pos, neg = s[l], s[~l]
    if len(pos) == 0 or len(neg) == 0:
        return float("nan")
    return float(((pos[:, None] > neg[None, :]).sum() + 0.5 * (pos[:, None] == neg[None, :]).sum()) / (len(pos) * len(neg)))


if __name__ == "__main__":
    bench = sys.argv[1]
    print("check: acentric info at sigma_A=0.2 is %.5f, small-signal formula %.5f; centric %.5f" % (info(0.2, False), 0.2 ** 4 / 2, info(0.2, True)))
    print("per reflection at sigma_A=0.95: acentric %.2f, centric %.2f nats" % (info(0.95, False), info(0.95, True)))
    for path in sys.argv[2:]:
        rows = []
        for ln in open(path):
            p = ln.split("|")
            if len(p) < 4:
                continue
            a = p[0].split()
            if int(a[6]) < 5:
                continue
            res = sorted(tuple(float(v) for v in x.split("/")) for x in p[2].split())
            Rt = float(p[1].split()[1])
            wrong = [R for R, fr in res if fr < 0.5]
            rows.append(dict(rho=float(a[7]), dof=int(a[4]), M=int(a[6]), e=ellg(bench, a[0], a[5]),
                             solved=res[0][1] >= 0.8, amb=(min(wrong) <= Rt) if wrong else None))
        print("\n%s: %d cases" % (path, len(rows)))
        per = np.array([r["e"] / r["dof"] for r in rows]); rho = np.array([r["rho"] for r in rows])
        print("correlation of log(eLLG/dof) with log(rho): %.3f; median eLLG per reflection %.2f" % (np.corrcoef(np.log(per), np.log(rho))[0, 1], np.median([r["e"] / r["M"] for r in rows])))
        am = [r for r in rows if r["amb"] is not None]
        print("ambiguity (a wrong structure fits as well as the true one), %d cases with a wrong structure found, %d ambiguous" % (len(am), sum(r["amb"] for r in am)))
        for nm, f in [("rho", lambda r: r["rho"]), ("eLLG/dof", lambda r: r["e"] / r["dof"]), ("eLLG", lambda r: r["e"]), ("reflections", lambda r: r["M"])]:
            print("   AUC of %-11s for 'unambiguous': %.3f   for 'solved': %.3f" % (nm, auc([f(r) for r in am], [not r["amb"] for r in am]), auc([f(r) for r in rows], [r["solved"] for r in rows])))
        print("eLLG/dof bin | cases | ambiguous | solved")
        for lo, hi in [(0, 2), (2, 4), (4, 6), (6, 10), (10, 20), (20, 1e9)]:
            c = [r for r in rows if lo <= r["e"] / r["dof"] < hi]
            if c:
                print("   %4.0f-%-5s | %3d | %3d | %3d (%.0f%%)" % (lo, "up" if hi > 1e8 else "%.0f" % hi, len(c), sum(bool(r["amb"]) for r in c), sum(r["solved"] for r in c), 100 * np.mean([r["solved"] for r in c])))

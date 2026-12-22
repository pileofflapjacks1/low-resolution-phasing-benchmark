"""
Rank-projection phasing on real diffraction data from the Crystallography Open
Database (triclinic entries, P1 or P-1; the solver itself always works in P1).

Usage:  python3 real_data_test.py <dir with ID.cif and ID.hkl> <ID> [d_min ...]

Only the measured intensities, the cell and the chemical formula go into the
solver.  The published coordinates are used afterwards, to score the answer.
"""
import re
import sys
import time
import numpy as np
from kh_rank_phasing import proj_rank, charge_flipping, TAU

Z = {"H": 1, "B": 5, "C": 6, "N": 7, "O": 8, "F": 9, "Na": 11, "Mg": 12, "P": 15, "S": 16,
     "Cl": 17, "K": 19, "Ca": 20, "Br": 35, "I": 53}


def num(s):
    return float(re.sub(r"\(.*?\)", "", s))


def read_cif(path):
    txt = open(path, encoding="latin-1").read().splitlines()
    cell = {}
    for ln in txt:
        m = re.match(r"_cell_(length_[abc]|angle_(alpha|beta|gamma))\s+(\S+)", ln)
        if m:
            cell[m.group(1)] = num(m.group(3))
    sg = next(re.sub(r"^\S+\s+", "", ln).strip().strip("'\"") for ln in txt if "_space_group_name_H-M" in ln)
    # atom loop
    i = next(k for k, ln in enumerate(txt) if ln.strip() == "_atom_site_fract_x")
    j = i
    while txt[j - 1].startswith("_atom_site_"):
        j -= 1
    cols = []
    k = j
    while txt[k].startswith("_atom_site_"):
        cols.append(txt[k].strip()); k += 1
    atoms = []
    while k < len(txt) and txt[k].strip() and not txt[k].startswith(("loop_", "_", "#")):
        f = txt[k].split()
        el = f[cols.index("_atom_site_type_symbol")] if "_atom_site_type_symbol" in cols else re.match(r"[A-Za-z]+", f[cols.index("_atom_site_label")]).group(0)
        el = re.match(r"[A-Z][a-z]?", el).group(0)
        xyz = [num(f[cols.index("_atom_site_fract_" + c)]) for c in "xyz"]
        occ = num(f[cols.index("_atom_site_occupancy")]) if "_atom_site_occupancy" in cols else 1.0
        atoms.append((el, xyz, occ)); k += 1
    el = [a[0] for a in atoms]; xyz = np.array([a[1] for a in atoms]); occ = np.array([a[2] for a in atoms])
    if sg.replace(" ", "") == "P-1":
        el, xyz, occ = el + el, np.vstack([xyz, -xyz]), np.concatenate([occ, occ])
        # atoms on inversion centres would be doubled: drop duplicates
        keep = []
        for a in range(len(el)):
            if not any(np.abs((xyz[a] - xyz[b] + 0.5) % 1 - 0.5).max() < 1e-3 for b in keep):
                keep.append(a)
        el, xyz, occ = [el[a] for a in keep], xyz[keep], occ[keep]
    elif sg.replace(" ", "") != "P1":
        raise ValueError("only P1 / P-1 handled, got " + sg)
    return cell, sg, el, xyz % 1.0, occ


def recip_metric(c):
    a, b, cc = c["length_a"], c["length_b"], c["length_c"]
    al, be, ga = (np.radians(c["angle_" + k]) for k in ("alpha", "beta", "gamma"))
    G = np.array([[a * a, a * b * np.cos(ga), a * cc * np.cos(be)],
                  [a * b * np.cos(ga), b * b, b * cc * np.cos(al)],
                  [a * cc * np.cos(be), b * cc * np.cos(al), cc * cc]])
    return G, np.linalg.inv(G)


def read_hkl(path):
    txt = open(path, encoding="latin-1").read().splitlines()
    i = next(k for k, ln in enumerate(txt) if ln.strip() == "_refln_index_h")
    cols = []
    while txt[i].startswith("_refln_"):
        cols.append(txt[i].strip()); i += 1
    cI = cols.index("_refln_F_squared_meas")
    out = {}
    for ln in txt[i:]:
        f = ln.split()
        if len(f) < len(cols):
            continue
        try:
            h = (int(f[0]), int(f[1]), int(f[2])); v = float(f[cI])
        except ValueError:
            continue
        out.setdefault(h, []).append(v)
    return {h: float(np.mean(v)) for h, v in out.items()}


class Problem:
    def __init__(self, cell, I, dmin):
        self.G, self.Gs = recip_metric(cell)
        smax = 1.0 / dmin
        n = int(np.ceil(smax * np.sqrt(np.diag(self.G)).max())) + 1
        g = np.arange(-n, n + 1)
        hkl = np.array(np.meshgrid(g, g, g, indexing="ij")).reshape(3, -1).T
        s = np.sqrt(np.einsum("ij,jk,ik->i", hkl, self.Gs, hkl))
        self.D = hkl[s <= smax + 1e-9]; self.s = s[s <= smax + 1e-9]
        self.Om = hkl[s <= smax / 2 + 1e-9]
        self.n = n
        lut = -np.ones((2 * n + 1,) * 3, int)
        lut[self.D[:, 0] + n, self.D[:, 1] + n, self.D[:, 2] + n] = np.arange(len(self.D))
        d = self.Om[:, None, :] - self.Om[None, :, :]
        self.idx = lut[d[..., 0] + n, d[..., 1] + n, d[..., 2] + n]
        assert (self.idx >= 0).all()
        self.mult = np.bincount(self.idx.ravel(), minlength=len(self.D)).astype(float)
        self.cov = self.mult > 0
        self.zero = int(lut[n, n, n])
        # measured intensities, Friedel-merged
        Iobs = np.full(len(self.D), np.nan)
        for k, h in enumerate(map(tuple, self.D)):
            v = [I[x] for x in (h, (-h[0], -h[1], -h[2])) if x in I]
            if v:
                Iobs[k] = max(np.mean(v), 0.0)
        Iobs[self.zero] = np.nan
        self.obs = ~np.isnan(Iobs)
        # normalise to |E|^2 with a smooth resolution-shell average
        nb = max(3, int(self.obs.sum() / 2 / 40))
        edges = np.quantile(self.s[self.obs] ** 2, np.linspace(0, 1, nb + 1))
        mid, mean = [], []
        for a, b in zip(edges[:-1], edges[1:]):
            m = self.obs & (self.s ** 2 >= a) & (self.s ** 2 <= b)
            mid.append(np.mean(self.s[m] ** 2)); mean.append(np.mean(Iobs[m]))
        scale = np.exp(np.interp(self.s ** 2, mid, np.log(mean)))
        self.E = np.where(self.obs, np.sqrt(np.nan_to_num(Iobs) / scale), 0.0)

    def lift(self, F):
        return F[self.idx]

    def average(self, T):
        re_ = np.bincount(self.idx.ravel(), T.real.ravel(), len(self.D))
        im = np.bincount(self.idx.ravel(), T.imag.ravel(), len(self.D))
        return (re_ + 1j * im) / np.maximum(self.mult, 1)


def rank_phasing(p, K, E0, rng, iters=3000, beta=0.9, tol=0.0):
    A = p.E.copy(); A[p.zero] = E0
    fix = p.obs.copy(); fix[p.zero] = True
    sel = p.obs & p.cov

    def PA(T):
        F = p.average(T)
        mod = np.maximum(np.abs(F), 1e-12)
        return p.lift(np.where(fix, F / mod * A, F))

    F0 = np.where(fix, A, 0.3) * np.exp(TAU * rng.random(len(p.D)))
    F0 = (F0 + np.conj(F0[::-1])) / 2
    F0[p.zero] = E0
    X = p.lift(F0)
    best = (np.inf, None, None)
    for it in range(1, iters + 1):
        PB, V = proj_rank(X, K)
        X = beta * (X + PA(2 * PB - X) - PB) + (1 - beta) * PB
        if it % 10 == 0:
            Fm = p.average(PB)
            R = np.abs(np.abs(Fm[sel]) - A[sel]).sum() / A[sel].sum()
            if R < best[0]:
                best = (R, Fm, V)
            if R < tol:
                break
    return best


def align(p, Frec, Ftrue, sel):
    """Best origin shift/hand; returns weighted mean phase error (deg)."""
    n = p.n; G = 8 * n + 8
    D = p.D[sel]
    ix = (D[:, 0] % G, D[:, 1] % G, D[:, 2] % G)
    out = 180.0
    for Fr in (Frec[sel], np.conj(Frec[sel])):
        prod = Fr * np.conj(Ftrue[sel])
        grid = np.zeros((G, G, G), complex); grid[ix] = prod
        c = np.abs(np.fft.fftn(grid))
        t = np.array(np.unravel_index(np.argmax(c), c.shape)) / G
        for step in (1.0 / G, 0.25 / G, 0.06 / G):
            g = np.arange(-2, 3) * step / 2
            cand = t + np.array(np.meshgrid(g, g, g, indexing="ij")).reshape(3, -1).T
            t = cand[np.argmax(np.abs((prod[None, :] * np.exp(-TAU * cand @ D.T)).sum(1)))]
        d = np.angle(prod * np.exp(-TAU * D @ t))
        w = np.abs(Ftrue[sel]) * p.E[sel]
        out = min(out, np.degrees((w * np.abs(d)).sum() / w.sum()))
    return out


def run(folder, cid, dmins, starts=6, iters=2000, seed=0):
    cell, sg, el, xyz, occ = read_cif(f"{folder}/{cid}.cif")
    I = read_hkl(f"{folder}/{cid}.hkl")
    heavy = [e != "H" for e in el]
    K = int(round(sum(o for o, h in zip(occ, heavy) if h)))
    zz = np.array([Z[e] for e in el]) * occ
    zh = zz[heavy]
    E0 = zh.sum() / np.sqrt((zh ** 2).sum())
    vol = np.sqrt(np.linalg.det(recip_metric(cell)[0]))
    print(f"COD {cid}  {sg}  V={vol:.0f} A^3  non-H atoms in cell K={K}  ({vol/K:.1f} A^3/atom)  elements {sorted(set(el))}")
    rng = np.random.default_rng(seed)
    for dmin in dmins:
        p = Problem(cell, I, dmin)
        Ftrue = np.exp(TAU * p.D @ xyz.T) @ zz
        sel = p.obs & p.cov
        t0 = time.time()
        runs = []
        for s in range(starts):
            R, F, V = rank_phasing(p, K, E0, rng, iters=iters)
            runs.append((R, align(p, F, Ftrue, sel)))
        runs.sort()
        tr = time.time() - t0
        # charge flipping on the same normalised data (unobserved reflections set to zero)
        A = p.E.copy()
        cf = []
        for kd in (1.0, 1.2):
            for s in range(2):
                Fc, Rc, _ = charge_flipping(p.D, A, p.zero, rng, iters=800, kdelta=kd)
                cf.append((Rc, align(p, Fc, Ftrue, p.obs)))
        cf.sort()
        print(f"  d>={dmin:4.2f} A  unique refl={int(p.obs.sum())//2:5d}  complete={p.obs.sum()/(len(p.D)-1):.2f}  rows/atom={len(p.Om)/K:4.1f}"
              f" | rank: lowest-R run R={runs[0][0]:.3f} err={runs[0][1]:5.1f} deg; all starts err=" + ",".join(f"{e:.0f}" for _, e in runs)
              + f" ({tr:.0f}s) | charge flipping: lowest-R err={cf[0][1]:5.1f}, best err={min(e for _, e in cf):5.1f}", flush=True)


if __name__ == "__main__":
    folder, cid = sys.argv[1], sys.argv[2]
    dm = [float(x) for x in sys.argv[3:]] or [0.85, 1.0, 1.2, 1.3, 1.4, 1.5, 1.7, 2.0]
    run(folder, cid, dm)

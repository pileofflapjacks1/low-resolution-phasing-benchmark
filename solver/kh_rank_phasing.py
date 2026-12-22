"""
Rank-projection phasing: ab initio phasing with a grid-free atomicity constraint.

Idea
  For K point atoms the Karle-Hauptman matrix  T[i,j] = E(h_i - h_j)  is
  Hermitian, positive semidefinite and has rank exactly K, at ANY resolution.
  So the phase problem is: find a matrix that is
      (A) Toeplitz-structured with the measured moduli |E(h)|, and
      (B) positive semidefinite of rank <= K.
  Both sets have exact, cheap projections (averaging + modulus reset; one
  eigen-decomposition).  We search for a point in both with a relaxed
  Douglas-Rachford (RAAR) iteration, then read the atoms straight off the
  matrix (ESPRIT-style), with no density map and no peak picking.

Baseline: charge flipping (Oszlanyi & Suto 2004) on the same data.

numpy only.  Run:  python3 kh_rank_phasing.py [quick]
"""
import sys
import time
import numpy as np

TAU = 2j * np.pi


# ----------------------------------------------------------------- test crystals
def random_structure(K, cell, dmin_atoms, rng):
    """K atoms in a cubic P1 cell (edge `cell` A), no two closer than dmin_atoms."""
    pos = []
    while len(pos) < K:
        p = rng.random(3)
        if all(np.linalg.norm(((p - q + 0.5) % 1 - 0.5) * cell) >= dmin_atoms for q in pos):
            pos.append(p)
    return np.array(pos)


def sphere(H):
    """Integer vectors with |h| <= H."""
    n = int(np.floor(H))
    g = np.arange(-n, n + 1)
    hkl = np.array(np.meshgrid(g, g, g, indexing="ij")).reshape(3, -1).T
    return hkl[(hkl ** 2).sum(1) <= H * H + 1e-9]


def structure_factors(pos, hkl, w=None):
    w = np.ones(len(pos)) if w is None else w
    return np.exp(TAU * hkl @ pos.T) @ w


# ------------------------------------------------------------- the KH machinery
class KH:
    """Index bookkeeping for the Karle-Hauptman matrix over a ball of reflections."""

    def __init__(self, H):
        self.D = sphere(H)                       # reflections with data
        self.Om = sphere(H / 2.0)                # rows/columns of the KH matrix
        n = int(np.floor(H))
        self.n = n
        lut = -np.ones((2 * n + 1,) * 3, int)
        lut[self.D[:, 0] + n, self.D[:, 1] + n, self.D[:, 2] + n] = np.arange(len(self.D))
        d = self.Om[:, None, :] - self.Om[None, :, :]
        self.idx = lut[d[..., 0] + n, d[..., 1] + n, d[..., 2] + n]
        assert (self.idx >= 0).all()
        self.mult = np.bincount(self.idx.ravel(), minlength=len(self.D)).astype(float)
        self.cov = self.mult > 0                 # reflections the matrix touches
        self.zero = int(lut[n, n, n])

    def lift(self, F):
        return F[self.idx]

    def average(self, T):
        re = np.bincount(self.idx.ravel(), T.real.ravel(), len(self.D))
        im = np.bincount(self.idx.ravel(), T.imag.ravel(), len(self.D))
        return (re + 1j * im) / np.maximum(self.mult, 1)


def proj_rank(T, K):
    """Nearest PSD matrix of rank <= K (Frobenius)."""
    w, V = np.linalg.eigh((T + T.conj().T) / 2)
    w, V = np.clip(w[-K:], 0, None), V[:, -K:]
    return (V * w) @ V.conj().T, V


def rank_phasing(kh, Aobs, K, rng, iters=2000, beta=0.85, tol=0.03, verbose=False):
    """Aobs: moduli on kh.D (index kh.zero holds F(0) = total scattering).
    Returns (F estimate on kh.D, R factor, iterations, eigenvectors)."""
    cov = kh.cov

    def PA(T):                                    # Toeplitz + measured moduli
        F = kh.average(T)
        mod = np.abs(F)
        F = np.where(mod > 1e-12, F / np.maximum(mod, 1e-12), 1.0) * Aobs
        F[kh.zero] = Aobs[kh.zero]
        return kh.lift(F)

    ph = np.exp(TAU * rng.random(len(kh.D)))
    F0 = Aobs * ph
    F0 = (F0 + np.conj(F0[::-1])) / 2             # sphere() ordering: -h is reversed
    F0[kh.zero] = Aobs[kh.zero]
    X = kh.lift(F0)
    best = (np.inf, None, None)
    for it in range(1, iters + 1):
        PB, V = proj_rank(X, K)
        # RAAR:  X <- beta*(X + PA(2PB - X) - PB) + (1-beta)*PB   (beta=1: Douglas-Rachford)
        X = beta * (X + PA(2 * PB - X) - PB) + (1 - beta) * PB
        if it % 5 == 0 or it == iters:
            Fm = kh.average(PB)
            R = np.abs(np.abs(Fm[cov]) - Aobs[cov]).sum() / Aobs[cov].sum()
            if R < best[0]:
                best = (R, Fm, V)
            if verbose and it % 50 == 0:
                print(f"   it {it:5d}  R={R:.4f}")
            if R < tol:
                return Fm, R, it, V
    return best[1], best[0], iters, best[2]


def esprit_atoms(kh, V):
    """Read atom positions off the signal subspace (shift invariance), no map."""
    Om = kh.Om
    n = kh.n
    lut = -np.ones((2 * n + 3,) * 3, int)
    lut[Om[:, 0] + n + 1, Om[:, 1] + n + 1, Om[:, 2] + n + 1] = np.arange(len(Om))
    mats = []
    for ax in range(3):
        sh = Om.copy(); sh[:, ax] += 1
        j = lut[sh[:, 0] + n + 1, sh[:, 1] + n + 1, sh[:, 2] + n + 1]
        ok = j >= 0
        mats.append(np.linalg.lstsq(V[ok], V[j[ok]], rcond=None)[0])
    # joint diagonalisation through a random combination
    c = np.array([0.53, 0.31, 0.16])
    _, E = np.linalg.eig(sum(ci * M for ci, M in zip(c, mats)))
    Ei = np.linalg.inv(E)
    z = np.array([np.diag(Ei @ M @ E) for M in mats]).T
    return (np.angle(z) / (2 * np.pi)) % 1.0


# ------------------------------------------------------------ baseline: flipping
def charge_flipping(D, Aobs, zero, rng, iters=2000, kdelta=1.1, tol=None):
    """Oszlanyi-Suto charge flipping.  Returns (F on D, R, iterations)."""
    n = int(np.abs(D).max())
    G = 4 * n + 4                                  # grid finer than 2x Nyquist
    ix = (D[:, 0] % G, D[:, 1] % G, D[:, 2] % G)
    F = Aobs * np.exp(TAU * rng.random(len(D)))
    F = (F + np.conj(F[::-1])) / 2
    F[zero] = 0
    grid = np.zeros((G, G, G), complex)
    obs = np.ones(len(D), bool); obs[zero] = False
    best = (np.inf, None)
    for it in range(1, iters + 1):
        grid[:] = 0
        grid[ix] = F
        rho = np.fft.ifftn(grid).real
        delta = kdelta * rho.std()
        rho = np.where(rho < delta, -rho, rho)
        Gf = np.fft.fftn(rho)[ix]
        R = np.abs(np.abs(Gf[obs]) - Aobs[obs]).sum() / Aobs[obs].sum()
        if R < best[0]:
            best = (R, Gf.copy())
        F = Aobs * np.exp(1j * np.angle(Gf))
        F[zero] = Gf[zero]
    return best[1], best[0], iters


# ------------------------------------------------------------------- evaluation
def phase_error(D, Frec, Ftrue, sel):
    """Amplitude-weighted mean phase error (deg) after the best origin shift and
    choice of hand.  Random phases give ~90 deg."""
    n = int(np.abs(D).max())
    G = 8 * n + 8
    ix = (D[sel, 0] % G, D[sel, 1] % G, D[sel, 2] % G)
    out = (180.0, None)
    for hand, Fr in ((1, Frec[sel]), (-1, np.conj(Frec[sel]))):
        grid = np.zeros((G, G, G), complex)
        grid[ix] = Fr * np.conj(Ftrue[sel])
        c = np.abs(np.fft.fftn(grid))
        t = np.array(np.unravel_index(np.argmax(c), c.shape)) / G
        best_t = t
        # refine the shift on a finer local grid
        for step in (1.0 / G, 0.25 / G, 0.06 / G):
            g = np.arange(-2, 3) * step / 2
            cand = best_t + np.array(np.meshgrid(g, g, g, indexing="ij")).reshape(3, -1).T
            sc = np.abs((Fr * np.conj(Ftrue[sel]))[None, :] * np.exp(-TAU * cand @ D[sel].T)).sum(1) * 0 + \
                np.abs(((Fr * np.conj(Ftrue[sel]))[None, :] * np.exp(-TAU * cand @ D[sel].T)).sum(1))
            best_t = cand[np.argmax(sc)]
        d = np.angle(Fr * np.conj(Ftrue[sel]) * np.exp(-TAU * D[sel] @ best_t))
        w = np.abs(Ftrue[sel])
        err = np.degrees((w * np.abs(d)).sum() / w.sum())
        if err < out[0]:
            out = (err, hand)
    return out[0]


def trial(K, cell, d_res, seed, noise=0.0, iters=2000, starts=3, do_cf=True, verbose=False, tol=0.03, beta=0.85):
    rng = np.random.default_rng(seed)
    pos = random_structure(K, cell, 1.4, rng)
    H = cell / d_res
    kh = KH(H)
    Ft = structure_factors(pos, kh.D)
    I = np.abs(Ft) ** 2
    if noise:
        I = np.clip(I * (1 + noise * rng.standard_normal(len(I))), 0, None)
        I = (I + I[::-1]) / 2
    A = np.sqrt(I)
    A[kh.zero] = K
    sel = np.ones(len(kh.D), bool); sel[kh.zero] = False
    res = {"nrefl": int(sel.sum()) // 2, "nOm": len(kh.Om)}
    t0 = time.time()
    best = (np.inf, None, 0)
    for s in range(starts):
        F, R, it, V = rank_phasing(kh, A, K, rng, iters=iters, verbose=verbose, tol=tol, beta=beta)
        if R < best[0]:
            best = (R, F, it, V)
        if R < tol or (noise and R < 2.0 * noise):
            break
    res["rank_R"] = best[0]
    res["rank_err"] = phase_error(kh.D, best[1], Ft, sel & kh.cov)
    res["rank_time"] = time.time() - t0
    res["rank_it"] = best[2]
    if do_cf:
        t0 = time.time()
        bcf = (np.inf, None)
        for s in range(starts):
            F, R, it = charge_flipping(kh.D, A, kh.zero, rng, iters=iters)
            e = phase_error(kh.D, F, Ft, sel)
            if e < bcf[0]:                     # generous to the baseline: best by true error
                bcf = (e, R)
        res["cf_err"], res["cf_R"] = bcf
        res["cf_time"] = time.time() - t0
    return res


if __name__ == "__main__":
    quick = len(sys.argv) > 1 and sys.argv[1] == "quick"
    K, cell = 12, 8.0
    print(f"K={K} equal point atoms, cubic P1 cell {cell} A, min distance 1.4 A")
    for d in ((1.0, 1.6) if quick else (0.8, 1.0, 1.2, 1.4, 1.6, 1.8, 2.0)):
        r = trial(K, cell, d, seed=1, iters=600 if quick else 2000, verbose=quick)
        print(d, r)

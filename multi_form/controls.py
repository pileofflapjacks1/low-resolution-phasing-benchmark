"""Extra controls, see PLAN_controls.md. First run prep.py 3.0.
controls.py scale : writes work/prep_dataonly.npz, measured amplitudes scaled between forms without any model
controls.py rot   : phasing with data-only scales, step 1 rotations, rough outline and true centres"""
import os, sys
from paths import *
sys.path.insert(0, os.path.join(ROOT, 'location'))
import numpy as np

if sys.argv[1] == 'scale':
    import loc
    z = dict(np.load(WORK + 'prep_3.0.npz'))
    a = loc.amplitudes('M')
    old = abs(z['M'])
    for i in range(6):
        k = loc.FORM == i
        s = (a[k] @ old[k]) / (a[k] @ a[k])
        print(loc.forms[i], 'R against model-based scaling %.3f, relative scale %.3f' % (abs(s * a[k] - old[k]).sum() / old[k].sum(), s))
    z['M'] = a / np.sqrt((a**2).mean()) * np.sqrt((old**2).mean())
    np.savez(WORK + 'prep_dataonly.npz', **z)
else:
    import tol2
    from tol2 import *
    tol2.B0[:] = abs(np.load(WORK + 'prep_dataonly.npz')['M'])
    q = np.load(ROTATION + 'rot_M_2.5_15.npz')
    idx = {'4lzt': 0, '193l': 1, '8dz7': 2, '1aki': 3, '2fbb': 4, '1ps5': 5}
    U = FULL[5]['R']
    P = []
    for p, F in zip(forms, FULL):
        cell = gemmi.read_structure(D + p + '.cif').cell
        A, B = np.array(cell.orth.mat), np.array(cell.frac.mat)
        # symmetry copy of the found rotation that lies nearest the one used for the true centre
        c = min((A @ r @ B @ q['q%d' % idx[p]] @ U for r, _ in F['ops']), key=lambda r: -np.trace(r @ F['R'].T))
        P.append((c, F['t']))
    setres(3.)
    Q, C = setup(outline('realistic'), P)
    y, c, R, r0 = solve(Q, np.random.default_rng(7), 16, 300)
    j = np.argmin(R)
    print('data-only scales, step 1 rotations, rough outline, true centres: misfit %.3f phase err %.0f random %.0f pos %s' % (R[j], score(y[:, j])[0], score(r0)[0], perr(P)))

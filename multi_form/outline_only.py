"""Control: how much phase does the outline alone carry? Fills it with uniform density at the true placements, no search.
Needs prep.py 3.0. Phase error over all six forms, better of the two signs; sharp outline and 20 A outline."""
from tol2 import *
for kind in ('exact', 'realistic'):
    G = outline(kind)
    F = np.concatenate([build(f, G, f['R'], f['t']) @ np.ones(len(G), np.float32) for f in FM])
    w = abs(np.load(WORK + 'prep_3.0.npz')['M'])
    s2 = info[:, 1]
    d = np.angle(F / truth)
    for name, k in (('all', s2 > 0), ('beyond 8 A', s2 < 1 / 64)):
        e = [np.degrees((w[k] * abs(np.angle(np.exp(1j * (d[k] + s))))).sum() / w[k].sum()) for s in (0, np.pi)]
        print('%-10s outline, %-10s phase error %.0f (%.0f with the other sign)' % (kind, name, min(e), max(e)))

"""
No-data control: the same entry with the structural information removed.

Usage:  python3 no_data_control.py <benchmark folder> <output folder> [seed]

For every entry and cut this writes a file with the same reflections, but with
the intensities shuffled among reflections of similar resolution.  The cell,
the space group, the contents, the number of reflections and the fall-off of
intensity with resolution are unchanged; the information about where the atoms
are is destroyed.

A method that relies on the data cannot solve the control.  A method that still
"solves" a control entry (as scored against the true structure) got the answer
from prior knowledge of chemistry, not from the measurement.  The control
success rate should be reported next to every benchmark result.
"""
import json
import os
import sys

import gemmi
import numpy as np


def shuffle_file(src, dst, cell, rng, shell=20):
    rows = [ln.split() for ln in open(src)]
    if not rows:
        open(dst, "w").close(); return
    hkl = [[int(v) for v in r[:3]] for r in rows]
    val = np.array([[float(r[3]), float(r[4])] for r in rows])
    order = np.argsort([-cell.calculate_d(h) for h in hkl])
    new = val.copy()
    for a in range(0, len(order), shell):
        idx = order[a:a + shell]
        new[idx] = val[rng.permutation(idx)]
    with open(dst, "w") as f:
        for h, v in zip(hkl, new):
            f.write("%4d %4d %4d %12.3f %10.3f\n" % (h[0], h[1], h[2], v[0], v[1]))


if __name__ == "__main__":
    bench, out = sys.argv[1], sys.argv[2]
    rng = np.random.default_rng(int(sys.argv[3]) if len(sys.argv) > 3 else 0)
    for cid in sorted(os.listdir(os.path.join(bench, "entries"))):
        edir = os.path.join(bench, "entries", cid)
        meta = json.load(open(os.path.join(edir, "meta.json")))
        cell = gemmi.UnitCell(*meta["cell"])
        os.makedirs(os.path.join(out, "entries", cid), exist_ok=True)
        with open(os.path.join(out, "entries", cid, "meta.json"), "w") as f:
            json.dump(meta, f, indent=1)
        for name in sorted(os.listdir(edir)):
            if name.endswith(".hkl"):
                shuffle_file(os.path.join(edir, name), os.path.join(out, "entries", cid, name), cell, rng)

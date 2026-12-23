"""
Build benchmark entries from Crystallography Open Database files.

Usage:  python3 build.py <folder with ID.cif and ID.hkl> <output folder> ID [ID ...]

For every structure this writes
  <out>/entries/ID/meta.json      cell, space group, cell contents, and for every
                                  resolution cut: reflections, completeness,
                                  reflections per coordinate (rho) and the
                                  information budget predicted by the margin law
  <out>/entries/ID/d<cut>.hkl     the data a method may use: h k l F^2 sigma,
                                  one line per unique measured reflection
  <out>/truth/ID.xyz              published non-hydrogen atoms (asymmetric unit),
                                  to be used for scoring only

Entries that fail a quality check are skipped with a reason on stderr.
Requires gemmi and numpy.
"""
import json
import math
import os
import sys

import gemmi
import numpy as np

CUTS = [2.5, 2.0, 1.7, 1.5, 1.2, 0.84]    # resolution cuts in angstrom (0.84 = full data, written as d0.8)
FULL = 0.84                               # every entry must be measured to here
POLAR = {"P 1": 3, "P 1 21 1": 1, "C 1 2 1": 1, "P 1 c 1": 2, "C 1 c 1": 2,
         "P n a 21": 1, "P c a 21": 1}    # free origin directions


def margin(rho):
    """Margin law: lowest amplitude R of a globally wrong structure (fit for rho 1.5-4)."""
    return 0.54 * math.exp(-3.57 / rho)


def read_reflections(path, sg, cell):
    """Unique measured reflections: {hkl in the asymmetric unit: (F^2, sigma)}."""
    doc = gemmi.cif.read_file(path)
    block = doc.sole_block() if len(doc) == 1 else doc[0]
    tab = block.find("_refln_", ["index_h", "index_k", "index_l", "F_squared_meas", "F_squared_sigma"])
    if len(tab) == 0:
        raise ValueError("no F_squared_meas")
    asu = gemmi.ReciprocalAsu(sg)
    ops = sg.operations()
    acc = {}
    for row in tab:
        try:
            h = [int(row[0]), int(row[1]), int(row[2])]
            f2, sig = gemmi.cif.as_number(row[3]), gemmi.cif.as_number(row[4])
        except ValueError:
            continue
        if h == [0, 0, 0] or math.isnan(f2) or math.isnan(sig) or ops.is_systematically_absent(h):
            continue
        key = tuple(asu.to_asu(h, ops)[0])
        acc.setdefault(key, []).append((f2, max(sig, 1e-6)))
    out = {}
    for key, v in acc.items():
        w = np.array([1 / s ** 2 for _, s in v])
        out[key] = (float(np.dot(w, [f for f, _ in v]) / w.sum()), float(1 / math.sqrt(w.sum())))
    return out


def possible(cell, sg, dmin):
    """All unique non-absent reflections to dmin."""
    return gemmi.make_miller_array(cell, sg, dmin, 1e6, True)


def build(folder, out, cid):
    st = gemmi.read_small_structure(os.path.join(folder, cid + ".cif"))
    sg = st.spacegroup
    if sg is None:
        raise ValueError("space group not recognised")
    cell = st.cell
    sites = [s for s in st.sites if s.element.name not in ("H", "D")]
    if any(s.occ < 0.99 for s in sites):
        raise ValueError("disorder (partial occupancy)")
    st.change_occupancies_to_crystallographic()
    if any(s.occ < 0.99 for s in sites):
        raise ValueError("atom on a special position")
    refl = read_reflections(os.path.join(folder, cid + ".hkl"), sg, cell)
    d = {h: cell.calculate_d(list(h)) for h in refl}
    n_full = len(possible(cell, sg, FULL))
    if sum(1 for h in d if d[h] >= FULL) < 0.9 * n_full:
        raise ValueError("data incomplete to %.2f A" % FULL)
    # agreement of the published model with the data (sanity check of the reader)
    calc = gemmi.StructureFactorCalculatorX(cell)
    hk = [h for h in refl if d[h] >= FULL and refl[h][0] > 0]
    fo = np.sqrt([refl[h][0] for h in hk])
    fc = np.abs([calc.calculate_sf_from_small_structure(st, list(h)) for h in hk])
    k = np.dot(fo, fc) / np.dot(fc, fc)
    r_model = float(np.abs(fo - k * fc).sum() / fo.sum())
    if r_model > 0.15:
        raise ValueError("published model disagrees with data, R=%.2f" % r_model)
    n_ops = len(sg.operations())
    n_asu = len(sites)
    n_cell = int(round(sum(s.occ * n_ops for s in sites)))
    dof = 3 * n_asu - POLAR.get(sg.hm, 0)
    comp = {}
    for s in sites:
        comp[s.element.name] = comp.get(s.element.name, 0) + s.occ * n_ops
    meta = {"cod_id": cid, "space_group": sg.hm, "cell": [round(x, 4) for x in cell.parameters],
            "volume": round(cell.volume, 1), "symmetry_operations": n_ops,
            "non_h_atoms_in_cell": n_cell, "non_h_atoms_in_asymmetric_unit": n_asu,
            "cell_contents_non_h": {e: int(round(v)) for e, v in sorted(comp.items())},
            "coordinates_to_find": dof, "published_model_R": round(r_model, 3), "cuts": {}}
    edir = os.path.join(out, "entries", cid)
    os.makedirs(edir, exist_ok=True)
    os.makedirs(os.path.join(out, "truth"), exist_ok=True)
    for cut in CUTS:
        keep = sorted(h for h in refl if d[h] >= cut)
        n_pos = len(possible(cell, sg, cut))
        rho = len(keep) / dof
        # the same data counted without using the symmetry (whole cell, Friedel pairs merged)
        p1 = set()
        for h in keep:
            for op in sg.operations():
                k = tuple(int(v) for v in np.array(h) @ (np.array(op.rot) // 24))
                p1.add(max(k, (-k[0], -k[1], -k[2])))
        n_prim = n_cell // (2 if sg.hm[0] in "CAI" else 1)   # a centred cell holds two primitive cells
        rho_p1 = len(p1) / (3 * n_prim - 3)
        meta["cuts"]["%.1f" % cut] = {"reflections": len(keep), "completeness": round(len(keep) / max(n_pos, 1), 3),
                                      "rho": round(rho, 2), "budget": round(margin(rho), 3),
                                      "rho_without_symmetry": round(rho_p1, 2)}
        with open(os.path.join(edir, "d%.1f.hkl" % cut), "w") as f:
            for h in keep:
                f.write("%4d %4d %4d %12.3f %10.3f\n" % (h + refl[h]))
    with open(os.path.join(edir, "meta.json"), "w") as f:
        json.dump(meta, f, indent=1)
    with open(os.path.join(out, "truth", cid + ".xyz"), "w") as f:
        for s in sites:
            f.write("%-2s %9.5f %9.5f %9.5f\n" % (s.element.name, s.fract.x, s.fract.y, s.fract.z))
    return meta


if __name__ == "__main__":
    folder, out = sys.argv[1], sys.argv[2]
    for cid in sys.argv[3:]:
        try:
            m = build(folder, out, cid)
            print(cid, m["space_group"], m["non_h_atoms_in_asymmetric_unit"], m["published_model_R"],
                  " ".join("%s:%s" % (c, v["rho"]) for c, v in m["cuts"].items()), flush=True)
        except Exception as e:                       # noqa: BLE001 - report and move on
            print("SKIP", cid, type(e).__name__, e, file=sys.stderr, flush=True)

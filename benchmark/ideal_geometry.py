"""
Build each molecule of an entry from its chemical diagram, not from the crystal.

Usage:  python3 ideal_geometry.py <folder with ID.cif> <benchmark folder> ID [ID ...]

The published structure is used only to read off which atoms are bonded, the
bond orders and the stereochemistry, which is what a chemist's drawing holds.
Fresh three-dimensional models are then generated with RDKit (ETKDG distance
geometry followed by MMFF94 relaxation), so bond lengths, angles, ring shapes
and torsions come from standard chemistry and not from the crystal.  Up to
eight distinct shapes (for example different ring puckers) are kept.

Writes <benchmark folder>/ideal/ID.xyz: one block per shape, separated by blank
lines; each block has one line per non-hydrogen atom, in the same order as
truth/ID.xyz:  element x y z (angstrom, arbitrary frame) molecule
Entries are skipped when a molecule sits on a symmetry element, when the bonds
cannot be assigned as a neutral molecule, or when no model can be built.
Requires gemmi, numpy and rdkit.
"""
import os
import sys

import gemmi
import numpy as np
from rdkit import Chem
from rdkit.Chem import AllChem, rdDetermineBonds

RAD = {"H": 0.31, "D": 0.31, "C": 0.76, "N": 0.71, "O": 0.66}


def assemble(st):
    """Group the listed atoms into bonded molecules; returns [(indices, cartesian coords)]."""
    cell, sg = st.cell, st.spacegroup
    orth = np.array(cell.orth.mat.tolist())
    sites = list(st.sites)
    frac = np.array([[s.fract.x, s.fract.y, s.fract.z] for s in sites])
    el = [s.element.name for s in sites]
    ops = [(np.array(op.rot) / 24.0, np.array(op.tran) / 24.0) for op in sg.operations()]
    shifts = np.array([[i, j, k] for i in (-1, 0, 1) for j in (-1, 0, 1) for k in (-1, 0, 1)])
    placed, out = {}, []
    for start in range(len(sites)):
        if start in placed:
            continue
        placed[start] = frac[start]; comp = [start]; stack = [start]
        while stack:
            u = stack.pop()
            for v in range(len(sites)):
                lim = 1.25 * (RAD[el[u]] + RAD[el[v]])
                for r, t in ops:
                    img = (r @ frac[v] + t) % 1.0 + shifts
                    dist = np.linalg.norm((img - placed[u]) @ orth.T, axis=1)
                    for k in np.where((dist < lim) & (dist > 0.4))[0]:
                        if v not in placed:
                            placed[v] = img[k]; comp.append(v); stack.append(v)
                        elif np.linalg.norm((img[k] - placed[v]) @ orth.T) > 0.1:
                            raise ValueError("molecule on a symmetry element or polymeric")
        out.append((comp, np.array([placed[a] for a in comp]) @ orth.T))
    return el, out


def build(el, comp, cart, seed=1, nconf=40, keep=8):
    """Fresh 3D models of one molecule: up to `keep` distinct shapes, lowest energy first.

    Two models count as the same shape when one can be laid on the other (same
    hand) within 0.25 A after twisting the rotatable bonds, so what is kept are
    the different ring shapes and the like.  Returns a list of coordinate arrays
    in the order of comp.
    """
    block = "%d\n\n" % len(comp) + "\n".join("%s %.4f %.4f %.4f" % (("H" if el[a] == "D" else el[a],) + tuple(c)) for a, c in zip(comp, cart))
    mol = Chem.MolFromXYZBlock(block)
    rdDetermineBonds.DetermineBonds(mol, charge=0)
    Chem.SanitizeMol(mol)
    Chem.AssignStereochemistryFrom3D(mol)
    new = Chem.Mol(mol)
    new.RemoveAllConformers()
    ids = list(AllChem.EmbedMultipleConfs(new, nconf, randomSeed=seed))
    if not ids:
        raise ValueError("embedding failed")
    try:
        res = AllChem.MMFFOptimizeMoleculeConfs(new, maxIters=2000)
        energy = [e for _, e in res]
    except Exception:                                   # noqa: BLE001 - keep the unrelaxed models
        energy = [0.0] * len(ids)
    order = [ids[k] for k in np.argsort(energy)]
    hv = [j for j, a in enumerate(comp) if el[a] not in ("H", "D")]
    loc = {j: k for k, j in enumerate(hv)}
    nbrs = {k: set() for k in range(len(hv))}
    for bnd in new.GetBonds():
        i, j = bnd.GetBeginAtomIdx(), bnd.GetEndAtomIdx()
        if i in loc and j in loc:
            nbrs[loc[i]].add(loc[j]); nbrs[loc[j]].add(loc[i])
    from molecule_search import Fragment
    frag = Fragment(list(range(len(hv))), new.GetConformer(order[0]).GetPositions()[hv], nbrs)

    def same(x, y):
        frag.ref = y - y.mean(0)
        ang = np.zeros(len(frag.tors))
        best = rmsd(x, frag.build(ang), mirror=False)
        for _ in range(2):
            for t in range(len(ang)):
                for v in np.linspace(-np.pi, np.pi, 36, endpoint=False):
                    trial = ang.copy(); trial[t] = v
                    r = rmsd(x, frag.build(trial), mirror=False)
                    if r < best:
                        best, ang = r, trial
        return best < 0.25

    kept = []
    for c in order:
        pos = new.GetConformer(c).GetPositions()
        if len(hv) < 4 or not any(same(pos[hv], k[hv]) for k in kept):
            kept.append(pos)
        if len(kept) == keep or len(hv) < 4:
            break
    return kept


def rmsd(a, b, mirror=True):
    """Best-fit rms distance between two coordinate sets (either hand if mirror)."""
    best = 9e9
    for sign in ((1, -1) if mirror else (1,)):
        p, q = a - a.mean(0), sign * (b - b.mean(0))
        u, s, vt = np.linalg.svd(p.T @ q)
        d = np.sign(np.linalg.det(u @ vt))
        r = u @ np.diag([1, 1, d]) @ vt
        best = min(best, np.sqrt(((p - q @ r.T) ** 2).sum() / len(a)))
    return best


if __name__ == "__main__":
    folder, bench = sys.argv[1], sys.argv[2]
    os.makedirs(os.path.join(bench, "ideal"), exist_ok=True)
    for cid in sys.argv[3:]:
        try:
            st = gemmi.read_small_structure(os.path.join(folder, cid + ".cif"))
            el, mols = assemble(st)
            heavy = [i for i, e in enumerate(el) if e not in ("H", "D")]
            shapes, closest = [], 0.0
            for comp, cart in mols:
                if all(el[a] in ("H", "D") for a in comp):
                    raise ValueError("loose hydrogen")
                shapes.append(build(el, comp, cart))
            nblock = max(len(s) for s in shapes)
            with open(os.path.join(bench, "ideal", cid + ".xyz"), "w") as f:
                for c in range(nblock):                  # block c: shape c of every molecule (cycling)
                    lines = {}
                    for k, ((comp, cart), sh) in enumerate(zip(mols, shapes)):
                        new = sh[c % len(sh)]
                        for j, a in enumerate(comp):
                            if el[a] not in ("H", "D"):
                                lines[a] = "%-2s %9.4f %9.4f %9.4f %d" % (el[a], new[j][0], new[j][1], new[j][2], k)
                    f.write("\n".join(lines[i] for i in heavy) + "\n\n")
            print(cid, "molecules", len(mols), "heavy atoms", len(heavy), "distinct shapes", " ".join(str(len(s)) for s in shapes), flush=True)
        except Exception as e:                          # noqa: BLE001 - report and move on
            print("SKIP", cid, type(e).__name__, str(e)[:80], flush=True)

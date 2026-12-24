# Phasing from several crystal forms (hen lysozyme)

The report is [REPORT.md](REPORT.md). In one line: with the molecule's outline and placement given, measured data from three to six crystal
forms gave phases from random starts, up to a sign; finding the placement from the data was only half solved, so this does not solve
an unknown structure.

The computations and writing were done by Claude, an AI model, at the author's direction. Only AI has reviewed it.

## Contents

| Path | What |
|---|---|
| `REPORT.md` | The report. Where it differs from the `RESULTS` files, the report is right |
| `PLAN*.md`, `*/PLAN*.md` | Plans and stop rules written before the runs, with dated amendments |
| `RESULTS*.md`, `*/RESULTS*.md` | Working notes on each step, as made at the time |
| `prep.py`, `solve.py`, `mapcheck.py` | Step 1: phases with the placement given |
| `controls.py`, `outline_only.py` | Scales from the data alone; how much the outline carries by itself |
| `tol.py`, `tol2.py`, `tol3.py` | How exact the placement must be |
| `rotation/` | Step 2: rotations from intensities |
| `location/` | Step 3: positions (failed) |
| `data/` | Structures and measured data for nine lysozyme entries |
| `results/` | Raw outputs, see `results/README.md` |

The scripts are research code: dense and lightly commented.

## Running

Python 3 with NumPy, SciPy 1.15 or later and gemmi. About 8 GB of memory. Large intermediate files go to `work/`, which git ignores.

```
python3 prep.py 3.0                                           # builds work/prep_3.0.npz, about 1 minute
python3 solve.py work/prep_3.0.npz M all 32 400 0.5 11        # measured data, all forms, 32 starts, seed 11
python3 solve.py work/prep_3.0.npz M all 32 400 0.5 3 shuffle # scrambled control
python3 solve.py work/prep_3.0.npz M 0,1,2 32 400 0.5 3 nosave  # first three forms only
python3 mapcheck.py                                           # needs the seed 11 run
python3 controls.py scale                                     # then solve.py work/prep_dataonly.npz M all 32 400 0.5 3 nosave
python3 controls.py rot
python3 tol2.py realistic,2,1,1                               # outline, degrees, angstrom, draw
cd rotation; python3 run.py M 2.5,15                          # M measured, X scrambled, S3 simulated
cd ../location; python3 joint2.py                             # needs nothing from work/
```

## Data

The files in `data/` are unmodified copies from the Protein Data Bank (via PDBe): 193l, 8dz7, 1aki, 2fbb, 1ps5, 4lzt, 7p6m, 2pc2, 2d4j.
PDB data are released under CC0. Please cite the original entries if you use them. The MIT licence of this repository covers the code, not these files.

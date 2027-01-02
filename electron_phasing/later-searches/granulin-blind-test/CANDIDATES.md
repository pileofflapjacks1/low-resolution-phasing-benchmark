# Which public images for a second blind test? (2026-12-31; records, listings and scripts only, no images downloaded)
**DONE, see RESULTS.md: not solved. The forecasts below were too hopeful.**
**Best: granulin, the shell protein of an insect virus (Zenodo 4327580, 6.4 GB, CC BY 4.0).**

## Why it fits
- New to this project: a 248-residue protein, one molecule per unit, none of whose structures we have opened. Known structures exist (5G0Z from X-ray laser, 6YNG from other electron data), so the answer can be judged afterwards.
- Cubic crystals (I23, 103 A): each measurement repeats 24 times by symmetry, more than any protein tried so far (lysozyme and proteinase K 16, papain 8).
- 31 crystals, 300 kV. The depositors' own script uses 22 of them to 2.2 A; we need 3.0 A. Images already in SMV format, with a DIALS script for geometry, so conversion is simple.
- Small and quick: 6.4 GB, against 23 GB for papain.

## Expected signal (simulate.py; another protein was placed in granulin's cell, its own structure was not used)
Noise was set so that the four lysozyme crystals give 34.5, as measured (they solved).
| Set | Simulated strength | Measured |
|---|---|---|
| Lysozyme, 4 crystals x 105 degrees | 34.6 | 34.5, solved |
| Papain, 12 x 94 degrees | 42.5 | 25.1, not solvable |
| Granulin, 22 crystals x 5 to 6 degrees | 27 to 31 | |
| Granulin, 31 crystals x 5 to 8 degrees | 35 to 40 | |
| MTH1, 83 x 19 degrees (assumed) | 27 | |
Papain shows that this can be 1.7 times too hopeful. My guess is a success chance of about one in three.

## Risks
- Radiation damage: only about 10 images per crystal are good, so each gives only about 5 to 10 degrees.
- Older camera mode (not electron counting), slightly charged samples, some split spots.
- In this symmetry each crystal can be indexed in two ways. The choice must come from agreement between crystals.
- The signal cannot be checked beforehand without the known structure, so a failure will not say why until the answer is recorded and the structure opened.

## Not chosen
| Set | Why |
|---|---|
| MTH1, Zenodo 14536385 and 15168593 (7.1 GB, 83 crystals) | Two molecules per unit, weaker in simulation, ligands differ. Second choice |
| Ribonucleotide reductase R2, 15783683 (19.5 GB, 69+ crystals) | About 680 residues per unit, simulated strength 22 with less noise |
| CTX-M-14, 15529745 (28 GB) | Low symmetry (P21), weak in earlier simulations |
| DtpAa, 13640518; Hsp31, 17685114 | P21; only 4 series |
| Cry11Aa, 15691475 (1.5 GB) | Large protein, statistics not checked |
| Papain second half | Papain is already opened, so not blind |
| Thermolysin, thaumatin, trypsin, xylanase, urate oxidase (SBGrid) | Host blocked here. 3 to 10 crystals each, urate oxidase 309 GB |
Searched: Zenodo (about 50 queries), SBGrid MicroED list, EMPIAR. Not searched: figshare, OSF, Dryad.

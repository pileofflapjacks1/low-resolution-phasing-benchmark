# Papain, first half: result (2026-12-29)
Verdict by the rule in PLAN.md: **STOP. Strength 24.2, rule 36. The second half (22.8 GB) is not worth fetching.** No phase search was run (needed 57).
Open test: the known structure (9NAE) was used to measure the strength. Not a blind test and not a solution.

| Check | Result |
|---|---|
| Usable crystals (rule 1) | 12 of 12; pairwise amplitude agreement 0.65 to 0.91, one pool |
| Misfit R per crystal, p01 to p12 | 0.25 0.57 0.24 0.27 0.26 0.39 0.29 0.26 0.22 0.22 0.24 0.27; median 0.26 (lysozyme 0.28) |
| Reference placed as a rigid body | amplitude correlation 0.83 at 3 A, moved under 0.3 degree and 0.2 A |
| Strength, 1,024 reflections, images as stored | **24.2** (simulation had predicted 40.8) |
| Control: scrambled | -2.3 (within 3 of zero) |
| Control: images mirrored | -15.1 |
| Control: opposite hand of the structure | -8.0 |

## Diagnostic, run after the strength was seen (does not change the verdict)
Each crystal alone: 12.3 3.2 12.1 8.6 13.1 10.2 5.8 11.4 9.7 11.9 7.2 7.2. All positive, so no crystal is reversed or carries no signal; p02 is weak.
Squares added, these would give about 34, still under 36. The pool gives 24.2.
CORRECTED the same day (see ../pooling-loss/RESULTS.md): about three quarters of that gap is an artefact of this comparison, because each single run picks its own 1,024 reflections. The first version guessed that crystals share errors; that is wrong for papain (about 1%).
If strength grew as the square root of the crystal count, 24 crystals would give about 34, against the 57 that the simulation gave for 24 solvable crystals.

## Departures and limits
- No reprocessing after the strength was seen. The headline is the first and only strength measured on all 12 (diagnostic runs are listed above).
- PLAN.md said processing choices come from indexing, residuals and symmetry only. Agreement with published papain amplitudes was also looked at during processing, and it exposed a wrong beam centre in p01 and p03. The new centre was chosen by indexed count and rotation residual. For p03 the selection rule was tightened (at least 95% of the best indexed count, then lowest residual) and the grid widened; p01 to p02 and p04 to p06 used the earlier rule (lowest residual alone).
- A converter fault meant about 9 GB was downloaded twice. The archive checksum could not be verified as a whole; p03 to p12 passed their own checksums, p01 and p02 were not checked.
- p02 is only 57% indexed, p12 66%: probably more than one lattice.
- The simulation over-predicted by 1.7x here, so its crystal counts (24 to solve papain) are too optimistic.

Files: code/, logs/, tables/L2.pkl.gz (spot tables, all 12), placed12.pdb. Raw images are not kept here.

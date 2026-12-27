# Second protein: tetragonal proteinase K (P43212). Written 2026-12-26 before any image was opened

Data: Zenodo 20086111, six lamellae, 60-80 degrees each, 200 kV, Ceta-D (9.3 GB). The other 14 sweeps (4.6 GB) are fetched only if stage 1 passes and more signal is needed.
Processing: DIALS with the depositors' import settings, known cell and space group. Intensities: summation, gain estimated from background noise. Processing choices use indexing rate, spot-position error and merging agreement only, never the known structure. lam11 (several lattices, as the depositors say) is dropped if its correlation with the other crystals is below 0.35.
Weights: the crambin software (version 2 settings unchanged) with the symmetry generalised (pipe4.py). The generalised program must first reproduce the crambin weights.

Stage 1, is the electron effect there? Uses the deposited structure (7SKX) as the judge.
At 3.0 A, 1,024 best connected reflections, z = score of the true phases divided by its random-phase spread. Simulation of 6 x 80 degrees gave z = 45 (simulated effect at the strength seen in crambin).
- PASS: z >= 15, and the scrambled control |z| < 4, and the mirror-image phases at least 10 below the true ones.
- WEAK: z between 5 and 15 with clean controls: effect real but too weak here; stop and report.
- FAIL: anything else.
Stage 2 (only after a pass): rough model with and without the electron terms, against standard refinement, with its own rules written before it is run.
Regression (passed): pipe4.py against the old crambin weights, correlation 0.9997.

## Result, stage 1 (2026-12-26): WEAK
Five crystals (lam11 dropped: several lattices), 3.0 A, 1,024 reflections: true phases z = 11.5, scrambled 0.1, mirror -3.4, inverted density -3.0. Needed 15; simulation gave 45. By the rule: no further download, no stage 2.
What follows is diagnosis, decided after seeing this, with the known structure used freely. It cannot turn the result into a pass.

## Processing error found, and one repeat of stage 1 (written before the repeat)
Looking for the reason, agreement of measured with known amplitudes was only 0.35 (crambin 0.85). Cause, visible without the structure: in the angle-dependent refinement the beam direction drifted up to 8 degrees from the detector normal, balanced by a shifted detector, so integration boxes were 20-60 frames long instead of a few and the geometry was wrong. Fixed: detector held, plus one common elliptical distortion (0.6% / -0.3%, from spot positions). 
Structure-free check: agreement between symmetry mates within a crystal went from 0.26-0.42 to 0.89-0.94, between crystals from 0.37-0.56 to 0.70-0.97.
Stage 1 is repeated once with the same threshold (z >= 15) and controls. Honest label: this is a second attempt, made after the first gave 11.5.
Note: crambin image set 2 was processed with the same faulty step (beam 4-6 degrees off); set 1 was not checked yet.

## Stage 1 repeat: PASS
z = 26.2 with 7SKX as deposited (rule: >= 15), mirror -4.9, scrambled 0.9. The deposited model sits slightly differently in these crystals (cell c 103.8, not 106.8 A). After moving it as a rigid body and refining it against the measured amplitudes (R 0.235, free R 0.279) z = 40.9, mirror -7.9, scrambled 0.2. The refined copy (sv/ref.pdb) is the judge from here on. It was refined without electron phase terms.

## Stage 2a, random start, no model (written before any search)
Five crystals, 3.0 A, 1,024 best connected reflections, 256 random starts, 1,500 sweeps, 0.9 to 0.45 of the median local weight, highest score wins (settings fixed on 24 December in the simulations). Control: scrambled weights, 256 starts.
SOLVED: winner's map correlation with the judge >= 0.5 (best over allowed origins), control <= 0.25, and the winner stands clear of the runner-up group (gap to the median larger than in the control).
Expectation written first: simulation with 6 x 80 degrees and z = 45 had the right answer scoring highest but 64 starts did not find it; 10 x 80 (z = 48) was solved by about 1 start in 64. So this is about even at best.

## Stage 2a with five crystals: NOT SOLVED
256 random starts: best score 3526 (median 3492), map correlation 0.01. Starting from the true phases the score settles at 3710 (correlation 0.65), so the right answer scores highest but is not reached: the same search limit as crambin with 20-24 crystals. Rule for more data met (stage 1 passed, more signal needed): the other 14 sweeps are fetched.
Scrambled control: best 4124, correlation 0.02 (higher score than the real data's winner, as seen with crambin).

## Stage 2b, rough model, five crystals (written before running anything of this kind on proteinase K)
Models: related proteins, chain A or E, common residues only, side chains cut to CB where the residue differs: aqualysin I (4DZT), thermitase (1THM), subtilisin Carlsberg (1CSE). Position: superposed on the known structure, i.e. placement is GIVEN here (depositors solved these crystals by molecular replacement, so placement is the easy part); stated as a limit.
Missing part: best-identity model with residues 101-190 of proteinase K deleted.
Method frozen from crambin: weighted model prior + electron terms, T = 2.5, 500 sweeps, 150 burn-in, 32 copies, seed 3, 1,024 reflections, 3.0 A. Standard route: Servalcat, 40 cycles, jelly body, same amplitudes; better of model map and 2mFo-DFc.
PASS: refined+electron phase error at least 3 degrees below the best standard result for all three models and at least 5 below for the missing-part case, with density at the deleted atoms at least 0.3 sigma higher; scrambled terms never better than the refined model.

## Stage 2b result (five crystals). Raw: m1.txt m2.txt m3.txt and the first run
Phase error, degrees: placed / best standard refinement / refined+electron / refined+scrambled
aqualysin 25.1 / 19.1 / 14.8 / 24.9; thermitase 40.4 / 28.1 / 18.1 / 33.6; subtilisin 39.9 / 29.6 / 18.6 / 35.7; aqualysin less 101-190: 35.1 / 30.0 / 20.2 / 34.3, density at the deleted atoms 0.59 / 0.69 / 0.99 / 0.65 (perfect 1.32).
All phase conditions PASS. Density gain 0.99 - 0.69 = 0.30 is right at the limit of 0.3 (see below for the unrounded value).

## Sixth lamella
With the distortion correction lam11 indexes as two lattices (96% of spots) with normal cells: used as lam111 and lam112 under the same selection rule (mean correlation >= 0.35).

## Stage 2a with seven data sets: NOT SOLVED
256 starts: best 3854, median 3814, map correlation 0.01-0.06; from true phases 3974 (0.57). Right answer still scores highest.

## Second batch (Zenodo 4121986, 4121978, 4121942, 4282541), written before its weights exist
Read with a free (triclinic) cell so that the elliptical distortion is absorbed; detector held. 18 of 23 sweeps usable (dropped: a2, a5 too few spots for the angle-dependent step; lamella 2 of 4282541, all three tilts, split or not indexed). Beam-stop masked in 4282541.
It does NOT match batch 1: amplitude agreement 0.16-0.48 between batches, 0.34-0.88 inside batch 2, 0.70-0.97 inside batch 1; long axis about 107 A against 104 A. Four sweeps (b6, b7, c5, d4) pass the 0.35 rule against batch 1 on average, but pooling two different packings mixes two sets of amplitudes, so batch 2 is analysed as its own data set (B), batch 1 as A. This departs from the pooling rule and is decided on agreement and cell only, before any phase information was used.
## Noise setting corrected (applies to A and B)
The export assumed 60 detector units per electron (the crambin camera). Measured from background variance: about 0.4 (batch 1), 0.44 (4282541), 0.011-0.016 (others). Factor 2.5 for blur between pixels: 1, 1.1, 0.04. The old value gave the strongest reflections too little weight. All earlier proteinase K numbers used the old value.
Rules, unchanged: effect check z >= 15 with 7SKX as deposited, mirror and scrambled |z| not above 5; random start: 256 starts, same settings, SOLVED if winner's map correlation >= 0.5, control <= 0.25, winner clear of the group. A and B are run once each with seed 1. That is the fourth and fifth random-start attempt on this protein; count them when judging.

## Result, batch A (7 data sets) with the corrected noise setting
Effect check z = 28.1 with 7SKX as deposited (25.7 before), 43.6 with the refined judge (39.0), controls clean. Random start, 256: NOT SOLVED: best 6655, median 6582, map correlation 0.04; from true phases 7031. Scrambled: 7428, 0.04.
## Batch B: first effect check FAILED (z 0.8), cause found with the known structure
Split by camera files: 6 sweeps from .mrc files z = 26.4 (mirror -0.9, scrambled -0.5): PASS. 4 best sweeps from .ser files z = -25.2. Sweep by sweep, the sine part of the effect has the right sign in 13 of 13 .mrc data sets (10.5 to 28.7) and the wrong sign in 12 of 12 .ser sweeps (-7 to -28), the cosine part is positive in all 25. That is exactly what a mirrored image does. Without the structure: weights from the two groups contradict each other (z = -6.8).
Correction: .ser geometry mirrored along the rotation axis. Same correction for all 12, no choice per sweep. Diagnosis used the known structure; the correction itself is one yes/no for the camera format.
Before running: with all 18 corrected the check should give clearly more than 26; then the random-start test on B, same settings and rule as above.

## Batch B after undoing the mirroring
Effect check PASS: z = 51.1, mirror -7.0, scrambled 0.6 (7SKX as deposited; amplitude agreement 0.82).
Random start, same rule, 256 starts: NOT SOLVED: best 10490, median 10355, map correlation 0.09; from true phases 12411 (0.80). The right answer now leads by 18%, so only the search fails.
## Exploration, not a pre-set test (written before it is run)
Because the lead is so large: longer runs around the melting point, and fewer or more reflections. Melting point is read from runs that start at the true phases, so this uses the known structure for tuning. A solution only counts if it stands out by score alone, and then needs a repeat with fixed settings, new seeds, and the scrambled control.
## Exploration result
In the melting test, short runs from RANDOM starts at a fixed temperature reached map correlation 0.80 (512 reflections, 300 sweeps, T 0.5) and 0.73 (1,024, T 0.7). The old schedule (0.9 to 0.45) starts far below the melting point (above 1.3 to 1.5 here); it was tuned on weaker data.
## Confirmation (fixed before running)
Schedule 1.5 to 0.5 of the median local weight, 1,500 sweeps, 256 starts, new seed 2, for 512 and for 1,024 reflections. Winner by score only. SOLVED: winner's map correlation >= 0.5, and stands clear of the median by more than in the scrambled control (same settings); control <= 0.25. Then: batch A with the same settings; and two independent halves of batch B solved separately and compared with each other, without the known structure.
## Confirmation result, 512 reflections: SOLVED
Winner 6962, median 5680, map correlation 0.84, phase error 18 degrees (true phases settle at 6966, 0.84). Scrambled: 6452, median 6302, 0.13.
Halves (fixed before running): half 1 = w1 w12 w13 d4 c5 a3 a6 a8 b6; half 2 = w3 w32 w33 d5 b7 a4 a7 a9 b2 (tilts of one lamella stay together). Same settings, seed 2, 512 reflections; compared on shared reflections over the four allowed origins.
1,024 reflections: winner 12398, median 10344, correlation 0.81, phase error 22 degrees; scrambled 11871, median 11720, 0.03. SOLVED under both settings. Repeat with seed 3 (512): 6960, 0.84.
Mirroring decided without the known structure: the same search on the uncorrected data finds nothing (best 5387, median 5299, 0.05), on the corrected data it stands far clear (6962 against 5680).
Batch A, same settings: NOT SOLVED (512: 3065, median 3007, 0.02, true phases 3241; 1,024: 6631, median 6558, 0.02, true 7031).
Halves of batch B: half 1 (z 43.1) SOLVED by 1 of 256 starts, 4385 against 4026 for the next, correlation 0.78, phase error 25. Half 2 (z 33.1) NOT SOLVED (0.16). So the agreement of halves could NOT be shown (0.12).
Density at the known atoms: 0.81 sigma from the solved phases, 0.92 from the true ones (1,024 reflections).
Limits: the hot schedule was found after the pre-set schedule had failed and was tuned using runs from the known phases; confirmed with new seeds but on the same images. The mirror fault was diagnosed with the known structure. 1,024 (or 512) strongest-linked reflections, not a full map; no model built. Batch A fails.

## CORRECTION (2026-12-27, after an independent agent review)
Unrounded density gain at the deleted residues is 0.9913 - 0.6919 = 0.2994, below the 0.3 rule. That condition narrowly FAILED; the earlier "0.30" was rounding. The phase-error conditions still pass.

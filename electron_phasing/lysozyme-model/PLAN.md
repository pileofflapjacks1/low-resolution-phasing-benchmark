# Predicted model + electron terms on lysozyme (written 2026-12-27 before anything of this kind was run on lysozyme)
Not blind: lysozyme structures were opened after the blind test ended, and the image orientation (mirrored) and the 4.6 deg/1.3 A shift of the molecule are known to me.
Independence. Model: AlphaFold2 run here on the sequence alone (no template, no alignment). AlphaFold was trained on the PDB, which holds hundreds of lysozyme structures, so the shape is not independent of them. Placement: full rotation and translation search from random/grid orientations against our amplitudes only, P43212, top solution by amplitude correlation; the known structure is not used. Image orientation: the setting (w3 as stored / w4 mirrored) in which the PLACED PREDICTED model's phases score higher.
Data: 32 sweeps, 3.0 A, weights of blind-test attempt 2, unchanged. 1,024 best connected reflections.
Method frozen from crambin/proteinase K: weighted model prior + electron terms, T 2.5, 500 sweeps, 150 burn-in, 32 copies, seed 3. Standard route: Servalcat, 40 cycles, jelly body, same amplitudes; the better of model phases and 2mFo-DFc is "standard".
Judge: 193L moved and refined against the same amplitudes without electron terms (this favours the standard route if anything).
Cases: complete prediction; prediction with residues 1-43, 44-86, 87-129 deleted after placement.
RULE A (complete): refined+electron phase error at least 3 deg below standard.
RULE B (missing thirds): mean over the three at least 5 deg below standard, each one lower, and mean density at the deleted atoms at least 0.3 sigma higher.
Both: scrambled terms never better than the refined model. PASS = A and B; one alone is reported as partly passed.
Expectation: true phases score 20.7 here against 40.9 for the proteinase K set used in the same test, so smaller gains are likely.
Model: rank 1 of 5 AlphaFold2 models, alignment of 113 relatives fetched from EBI (first try without relatives gave confidence 45-53 and was discarded), no templates.
Placement try 1: no clear winner (best 0.164, next 0.152). The final step refined straight to 3.4 A from 6 degree/2 A steps, too narrow. Try 2: 400 candidates refined at 5 A first, then 4 A; code checked on simulated amplitudes. A placement counts as found if the best score is at least 1.3 x the second distinct one.
Placement try 2: FOUND, amplitude correlation to 3.4 A 0.614, next distinct 0.154.
## RESULT: NOT PASSED (A fails, B fails)
Image orientation from the placed predicted model: mirrored (z 17.6; as stored -9.4). Judge: R 0.274, free 0.333.
Phase error, degrees: best standard / refined+electron / refined+scrambled; density at deleted atoms best standard / electron
complete 9.8 / 10.1 / 15.3; no gain (rule A: 3 lower)
less 1-43 29.5 / 25.1 / 34.1; 0.87 / 0.95
less 44-86 27.8 / 23.0 / 33.9; 0.73 / 0.87
less 87-129 23.8 / 20.7 / 28.8; 0.77 / 0.87
Rule B: mean gain 4.1 (needed 5), all three lower, density gain 0.11 (needed 0.3). Scrambled never better (met).
The judge and the refined prediction were refined against the same amplitudes, so 9.8 deg for the complete model is probably optimistic.

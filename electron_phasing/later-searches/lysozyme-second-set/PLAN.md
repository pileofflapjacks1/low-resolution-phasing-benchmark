# Lysozyme on the Apollo detector (Zenodo 15527919). Rules written before the download, 2026-12-29
Data: four tilt series, 200 kV, 0.3 deg/s, 3 s frames: 1 apo, 1 co-crystallised and 2 soaked with triacetylchitotriose (sugar). Known beforehand: file names and sizes only. Crystal form, tilt range and quality not known.
This is an OPEN check, not a blind test: the known lysozyme structure is used to measure strength.
## Questions and rules
0. Usable: a series counts if it indexes in one lattice, tetragonal ~78 78 37 A, P43212, and its amplitudes agree with the others at median >= 0.35 (same rule as before). Another crystal form: report, no pooling.
1. Do these intensities fit the scattering model better than the old lysozyme set (R about 0.5; other proteins 0.13 to 0.27)? Same program (pipe4.prepare, tau 0.24, 34 paths, 1,400 families, 3.0 A or the data limit), median R over the usable series, as printed per crystal: <= 0.35 BETTER; 0.35 to 0.45 A LITTLE BETTER; > 0.45 NO BETTER.
2. Strength = score of the true phases on 1,024 reflections in units of the random spread (gate.py), reference = lysozyme placed as a rigid body (sugar-free) in the measured amplitudes. Primary pool: all usable series, if apo-to-sugar agreement is within 0.10 of sugar-to-sugar agreement; otherwise the larger group.
   >= 33: go on to the search. < 33: STOP, no search. (Solved cases so far began at 33 to 44.)
   Controls: scrambled within 3 of zero. The mirror setting is the one with positive sine part; both reported.
3. Search if allowed: frozen settings (FROZEN.md), 512 then 1,024 reflections, 256 starts, seed 2, scrambled controls; claim rule as in blind-test/PLAN.md. SOLVED only if the claim rule passes and map correlation >= 0.5.
4. If stopped: report how many series of this quality would be needed for 33 to 51, by (target/measured)^2.
Expectation written now: four series probably give 250 to 450 degrees; at proteinase K quality that is strength 25 to 33, so a stop is the likelier outcome.
Processing choices may use indexing, spot residuals and symmetry agreement, not strength. Any second attempt after seeing strength is reported as such.
Processed tables are kept in this folder.
Tue Dec 29 18:12:12 UTC 2026
## Processing notes, before any strength was calculated
Four series of 111 to 122 frames of 0.9 degree, all tetragonal, cell about 78.3 78.3 38.2 A. Effective distance 1245 mm for the 0.016 mm (2x2 binned) pixel, axis azimuth 177.9 degrees, 19 detector units per electron. Spots indexed: soak cocktail 90%, co-crystal 61% (second, split lattice), soak 99%, apo 97%.
Fault fixed before use: pixels with zero counts were rejected as untrusted, so only 4,000 of 54,000 spots were integrated the first time.
Amplitude agreement to 2.2 A: sugar-sugar 0.70 to 0.76, apo-sugar 0.44 to 0.57. By rule 2 the primary pool is the three sugar crystals; all four together is secondary.
Look before the pool was final: soak cocktail + co-crystal + apo gave R 0.27, 0.34, 0.29.
## Exploratory search, written before it is run (2026-12-29)
THIS GOES PAST THE STOP RULE. The pre-written test ended with strength 25.9 (31.1 with four), below 33: that stays the headline whatever is found here.
Data: Q.pkl, all four crystals, images as stored. That orientation was chosen with the known structure, so this is not blind.
Settings, frozen as before: 3.0 A, 512 best-linked reflections, then 1,024; 256 random starts each, seed 2, 1,500 sweeps, temperature 1.5 to 0.5 of the median local weight; highest score wins. Scrambled control for each (same starts and settings). The search reads no structure.
SOLVED at a size only if all hold: (a) (best - median)/median at least twice the scrambled control's; (b) at least 3 of the top 8 starts agree at map correlation >= 0.7; (c) winner's map correlation with placedS.pdb >= 0.5 over allowed origins; (d) control's winner <= 0.25.
Anything else is NOT SOLVED; a winner passing only (c) is reported as "right answer found but not recognisable without the structure".
Also reported: score reached from the true phases against the best found (search limit or signal limit).
If solved at either size: the same runs on S.pkl (three sugar crystals). No other settings, seeds or subsets under this heading; two sizes = two tries, both reported.

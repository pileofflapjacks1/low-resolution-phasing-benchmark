# Blind test: tetragonal lysozyme (Zenodo 6037632). Written before the download, 2026-12-26
Settings: FROZEN.md, unchanged. Known beforehand and allowed: protein composition, cell (about 77-79, 77-79, 37-38 A), space group P43212, all published with the data.
Not allowed before the answer is recorded: any use of a lysozyme structure, or amplitudes or phases from one. (9ORZ was used for a simulation of feasibility only.)
Processing choices may only use: indexing, spot residuals, agreement between symmetry mates and between sweeps, fit of the amplitude model, and the search score.
Selection: median amplitude agreement with the other sweeps >= 0.35. Files marked conv_error: use the raw tiff if readable, otherwise skip.
Resolution 3.0 A (or the data limit, set where mean I/sigma of merged data falls below 1, if worse).
Search: 512 reflections, 256 starts, seed 2, 1.5 to 0.5; then 1,024; scrambled controls of both.
Claim written before comparison: SOLVED claimed if (best - median)/median is at least twice that of the scrambled control AND at least 3 of the top 8 starts agree with each other at map correlation >= 0.7 (best over allowed origins).
Judged afterwards: map correlation with the known structure >= 0.5 (either hand reported apart).
If no claim is made, the result is NOT SOLVED, whatever a later look shows.
## Processing notes (no structure used)
Rotation axis in the headers was wrong; found from how well spots fall on lattice planes (219.5 degrees, same for all). Common distortion 2.3%, distance 1450. 42 readable sweeps, 36 with an angle-dependent refinement; 5 conv_error sweeps skipped. Units per electron 2.5 (slope 1.0). Kept (agreement >= 0.35): r7_10,r7_12,r7_14,r7_15,r7_16,r7_17,r7_18,r7_2,r7_20,r7_22,r7_24,r7_26,r7_27,r7_28,r7_3,r7_30,r7_31,r7_33,r7_4,r7_5,r7_6,r7_7,r7_8,r7_9,r8_1,r8_13,r8_16,r8_17,r8_2,r8_3,r8_5,r8_7
Both image orientations (as stored, w1; mirrored, w2) are searched, since only one can be right and nothing in the geometry tells. The claim rule applies to each; two tries are counted.
## Attempt 1 (recorded before looking at any structure)
512 reflections, 256 starts, seed 2: as stored gap 0.0205 (scrambled 0.0256), mirrored gap 0.0251 (scrambled 0.0157), no agreement among the top 8 in any run. NOT SOLVED. 1,024 not run.
Fault then found without a structure: reflections under the direct beam (d 40-55 A) had intensities near -13,000 with noise near 9,000, which wrecked the amplitude fit (R 0.59, 12 of 32 sweeps with model agreement below 0.7) and the agreement numbers used for selection.
Fix = attempt 2: drop d > 22 A and spots whose background noise is > 10x typical at that angle (code/clean.py). Everything else frozen. Two attempts are counted from here on.
## Attempt 2 ANSWER (written Sun Dec 27 00:48:34 UTC 2026 before any lysozyme structure was opened): NOT SOLVED
No run passes the claim rule: no two of the top 8 starts agree, gaps are not twice the control's. Output:
['w3.pkl', '512', '8', '2'] 256 starts: top [2472.3, 2472.1, 2465.4, 2463.6, 2460.4, 2459.1, 2456.9, 2453.3] median 2422.7 gap 0.0205 | agreement with the winner [1.0, 0.07, -0.02, 0.09, 0.01, 0.05, 0.03, 0.06] largest group 1 of 8 78s
['w3.pkl', '512', '8', '2', 'scr'] 256 starts: top [2984.7, 2976.7, 2974.6, 2966.5, 2965.5, 2963.9, 2962.6, 2962.2] median 2922.0 gap 0.0214 | agreement with the winner [1.0, 0.02, 0.04, -0.0, 0.07, 0.05, 0.1, 0.09] largest group 1 of 8 91s
['w4.pkl', '512', '8', '2'] 256 starts: top [2479.0, 2467.9, 2464.4, 2460.4, 2458.9, 2458.6, 2455.3, 2453.7] median 2421.7 gap 0.0237 | agreement with the winner [1.0, 0.05, 0.06, 0.02, 0.38, 0.07, 0.06, 0.02] largest group 1 of 8 71s
['w4.pkl', '512', '8', '2', 'scr'] 256 starts: top [2991.1, 2990.4, 2981.8, 2978.4, 2973.2, 2972.1, 2971.2, 2966.8] median 2924.7 gap 0.0227 | agreement with the winner [1.0, -0.02, 0.04, 0.04, 0.06, 0.08, 0.05, 0.03] largest group 1 of 8 70s
['w3.pkl', '1024', '8', '2'] 256 starts: top [4266.2, 4264.4, 4258.6, 4258.5, 4254.9, 4246.5, 4244.5, 4243.6] median 4199.8 gap 0.0158 | agreement with the winner [1.0, 0.05, 0.04, 0.05, 0.03, 0.02, -0.01, 0.02] largest group 1 of 8 142s
['w3.pkl', '1024', '8', '2', 'scr'] 256 starts: top [5006.0, 5002.2, 4998.6, 4997.3, 4994.2, 4990.0, 4989.7, 4987.7] median 4939.7 gap 0.0134 | agreement with the winner [1.0, 0.04, -0.01, 0.05, 0.03, 0.07, 0.02, 0.11] largest group 1 of 8 172s
['w4.pkl', '1024', '8', '2'] 256 starts: top [4265.7, 4252.7, 4252.6, 4252.2, 4251.9, 4249.1, 4248.8, 4247.3] median 4199.2 gap 0.0158 | agreement with the winner [1.0, 0.05, 0.02, 0.08, 0.07, 0.05, 0.08, -0.0] largest group 1 of 8 162s
['w4.pkl', '1024', '8', '2', 'scr'] 256 starts: top [5038.6, 5019.6, 5017.1, 5014.9, 5012.4, 5004.7, 5000.9, 4997.8] median 4937.9 gap 0.0204 | agreement with the winner [1.0, 0.03, 0.03, 0.04, -0.0, 0.06, 0.04, 0.0] largest group 1 of 8 142s
END
Anything below this line uses the known structure and is diagnosis, not a blind test.
## Diagnosis (uses the known structure, not blind)
- Measured amplitudes vs 193L as deposited: 0.23 (normalized by shell, to 3 A). After moving the molecule as a rigid body by 4.6 deg and 1.3 A: 0.66. Same answer from 5 of 12+ starting positions. So indexing is right; the molecule sits differently (c about 36.3 A in the sweeps vs 37.8 A published; drying is a guess).
- True phases (moved model) score z 17.3 (512) and 20.7 (1,024) with the mirrored images, -9.1/-10.7 as stored, about 0 scrambled and other hand -2. Every one of the 32 sweeps is positive (1.7 to 8.7).
- Score of the true phases 1,861 vs 4,266 best found and 4,199 median: false phase sets score higher, so this is too weak a signal, not a search problem. Simulations before the download: z 50.8 solved, z 25.1 and 22.7 not. z here may be understated because the reference is an unrefined moved model.

# Lysozyme, Apollo detector: result (2026-12-29)
**By the rules in PLAN.md: fit BETTER, strength below 33, STOP. No phase search was run.**
| Question | Rule | Result |
|---|---|---|
| 1. Misfit R per crystal (pipe4, 3.0 A) | median <= 0.35 = better | 0.27, 0.35, 0.23, 0.29 (cocktail soak, co-crystal, soak, apo): median 0.28, BETTER |
| 2. Strength, three sugar crystals (primary) | >= 33 to go on | 25.9: STOP |
| same, all four (secondary) | | 31.1 |
| Controls | scrambled within 3 of zero | -1.6 and -0.1; mirrored images -13.4 and -16.0; other hand -2.4 and -2.7 |
Images as stored are the right setting (not mirrored). Reference: 193L moved as a rigid body by about 1 degree and 0.5 A, no sugar included; amplitude correlation 0.80 (0.83 with four). As deposited it already agreed at 0.58 (3 A, by shell), so this packing is the published one, unlike the old set.
Per crystal (from the four-crystal weights): strength 20.2, 8.5, 20.6, 13.6; per root spot 0.192, 0.079, 0.199, 0.129. Old lysozyme: 32 sweeps gave 20.7 together. The two soaked crystals equal proteinase K A quality (0.184), as best-experiment/ predicted for that fit.
Crystals needed for strength 33 to 51, by (target/measured)^2: about 3 to 7 like the two soaked ones, 5 to 12 at the average of the three sugar crystals. Not measured; the start of solving has no sharp threshold.
Cautions: open test, known structure used to measure strength. An unrefined reference may understate strength. The co-crystal is split (61% of spots indexed). Apo and sugar crystals differ (amplitude agreement 0.44 to 0.57 against 0.70 to 0.76), so 31.1 mixes two slightly different structures. Fitted thickness sits at the top of the program's range (7,000 A) for three crystals, so it is not a measurement of thickness.
Files: tables/L.pkl all spots (I, variance, geometry), L2.pkl cleaned, S.pkl.gz and Q.pkl.gz weights (three sugar crystals, all four), logs, placedS.pdb, code/. Raw images not kept.

# Exploratory search on all four crystals (past the stop rule, rules in PLAN.md): NOT SOLVED
The headline of the pre-written test is unchanged: strength 25.9 (31.1 with four), below 33.
None of the 16 top starts resembles the known structure and no two agree, at 512 or 1,024 reflections. Starting from the true phases the score settles at 5,004 (1,024) and 2,370 (512); the best false answers reach 5,018 and 2,402. So the right answer does not stand out: signal, not only the search, is the limit. It lies close, though: at 1,024 it beats all but the very best false answers. The sugar-only run was conditional on a solution and was not run.
Raw output:
['Q.pkl', '512', '8', '2'] 256 starts: top [2401.7, 2387.8, 2387.7, 2387.3, 2385.6, 2384.6, 2383.9, 2380.3] median 2353.7 gap 0.0204 | agreement with the winner [1.0, 0.06, -0.03, 0.06, 0.04, 0.02, 0.04, 0.02] largest group 1 of 8 18s
['Q.pkl', '512', '8', '2', 'scr'] 256 starts: top [3063.7, 3063.2, 3062.6, 3059.5, 3056.7, 3056.0, 3055.4, 3055.0] median 3009.2 gap 0.0181 | agreement with the winner [1.0, 0.07, 0.03, 0.06, 0.07, 0.04, 0.0, 0.06] largest group 1 of 8 19s
['Q.pkl', '1024', '8', '2'] 256 starts: top [5018.0, 5006.6, 4993.1, 4986.4, 4986.3, 4983.8, 4982.5, 4980.6] median 4936.5 gap 0.0165 | agreement with the winner [1.0, 0.03, 0.02, 0.04, 0.05, 0.01, 0.05, 0.05] largest group 1 of 8 50s
['Q.pkl', '1024', '8', '2', 'scr'] 256 starts: top [6487.5, 6485.4, 6483.7, 6478.7, 6476.1, 6472.6, 6472.6, 6468.3] median 6406.2 gap 0.0127 | agreement with the winner [1.0, 0.06, 0.08, 0.08, 0.05, 0.04, 0.01, 0.04] largest group 1 of 8 53s
Q.pkl 1024 measured cc of top 8 [-0.0, 0.07, 0.04, 0.04, -0.01, 0.04, 0.06, 0.03] other hand 0.01 phase error 90 best 5018 median 4936
  from true phases: score 5004 cc 0.60 (max possible 0.96)
Q.pkl 1024 scrambled cc of top 8 [0.03, 0.02, 0.04, 0.05, 0.01, 0.02, 0.06, 0.03] other hand -0.00 phase error 89 best 6487 median 6406
Q.pkl 512 measured cc of top 8 [0.08, 0.01, 0.11, 0.06, 0.05, 0.04, 0.04, 0.05] other hand 0.06 phase error 83 best 2402 median 2354
  from true phases: score 2370 cc 0.54 (max possible 0.96)
Q.pkl 512 scrambled cc of top 8 [0.08, 0.03, 0.0, 0.05, 0.06, 0.04, 0.03, 0.06] other hand 0.10 phase error 84 best 3064 median 3009

Controls for the exploratory search: scrambled controls at both sizes were run. Not done: the three sugar crystals alone (only planned if all four solved).

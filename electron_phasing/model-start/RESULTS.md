# Results (2026-12-26). Both rules PASSED on set 2. Rules: PLAN.md; raw output: final.txt, rand.txt, rand2.txt

20 of 31 crystals of set 2. Mean phase error in degrees (1,024 reflections, weighted by amplitude, against 9PIS)
| start | model alone | + electron terms | + scrambled terms |
|---|---|---|---|
| pred1 (AlphaFold2, few-sequence alignment, 0.94 A CA rmsd) | 47.0 | 24.5 | 53.9 |
| 1okh (22/46 identical) | 40.9 | 24.0 | 49.8 |
| 2plh (16/46) | 43.3 | 24.7 | 51.4 |
| 3szs (14/46) | 48.9 | 25.3 | 57.0 |

Missing parts (1okh placed whole, part deleted before phasing), density in sigma at the true atoms; true phases give 2.2-2.3
| deleted | model alone | + electron | + scrambled |
|---|---|---|---|
| 1-15 | 0.54 | 1.56 | 0.48 |
| 16-30 | 0.54 | 1.51 | 0.49 |
| 31-46 | 0.66 | 1.68 | 0.62 |

Fewer crystals (not in the rule), model -> combined (scrambled): 10 crystals pred1 46.9 -> 35.0 (51.4), 1okh 41.4 -> 32.1 (48.4); 5 crystals pred1 47.0 -> 42.1 (51.3), 1okh 43.3 -> 39.8 (47.1).

Without a model, 128 random starts each: 20 crystals SOLVED by 1 start (Q 4622, next 4459, cc 0.74); 10 and 5 crystals 0 of 128, and there false answers score higher than the true phases (3343 v 3244; 2655 v 2582), so a better search cannot help.
So the plan's premise "20 are too few" was wrong for this subset (set 1 subsets of 20 did fail). The gain from the model is certainty and lower error at 20, and usable phases at 10.

Placement: Q of the placed model's own phases is 79-324 for the right placement against 6-47 for the best different one, at 5 to 20 crystals, without using it to place.
Failures in development: a 24-residue piece of 1okh, 3szs with a smaller rotation search, and pred1 with residues 31-46 removed could not be placed by amplitudes. Restarting the plain search from the model phases made them worse (41 -> 59 deg); the model must stay in as a weighted prior.

Limits: one 46-residue protein; crambin in AlphaFold's training data; related structures were placed whole in the missing-part test; no comparison with standard refinement/density modification, which may do as well at 2 A; set 2 indexing was fixed earlier with both sets. Two quick web searches found no earlier combination of a placed model with three-beam terms from ordinary electron data; that is not a full prior-art check.

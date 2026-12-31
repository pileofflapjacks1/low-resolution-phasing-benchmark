# Equal-time comparison: growing search against ordinary search
Written 2026-12-29 (Pacific), before any run. No download. Nothing is tuned: growing search = `beam5.py`, frozen, seed 1.
**Two controls, same reflections count (1,024), each given at least the wall time of the growing run on the same set, same 4 cores, nothing else running:**
- A, ordinary search exactly as frozen before (its own reflection order, temperature 1.5 to 0.5).
- B, ordinary search given the growing search's advantages except growth: its reflection order and its data-set temperature rule (from 40% to 95% of the settled score), 1,500 sweeps. This is the fairer test of whether GROWTH matters.
Solved = the top-scoring answer has map correlation at least 0.5 with the known structure.
**Crambin, 12 fresh random draws, never run:** 24 crystals, draws 11 to 16; 20 crystals, draws 11 to 16.
**CLEAR WIN = the growing search solves at least 4 more of the 12 sets than A and at least 4 more than B, and no scrambled copy of a solved set (first two) gives a solution.**
Order, to save time without changing the outcome: growing search on all 12 first. If it solves fewer than 4, a win is impossible: stop. Then controls on the sets it solved; if a win has become impossible, stop. Only then controls on the rest.
**Proteinase K A, 3,000 families:** the growing search took 424 s and 442 s (seeds 11 and 12, both solved). A and B each get 866 s on the same weights. GAIN CONFIRMED if neither has a right top answer; if either finds it, the claim is corrected to a speed ratio. One scrambled growing run with the current settings, which had not been done.
**Lysozyme only if CLEAR WIN and GAIN CONFIRMED.** Then once, as in PLAN2.md. Otherwise stop and report, no tuning.
Expected beforehand: proteinase K confirmed; crambin clear win unlikely (about 15%).

## Log
Proteinase K A, 3,000 families, 866 s each: **A 0.85, 8 right starts of 5,440; B 0.85, 4 right of 5,440. GAIN NOT CONFIRMED.** Rate about 1 in 900 starts, 6 starts a second, so a right answer every 2 to 4 minutes, like the growing search. With that rate 1,280 starts miss it one time in four. Lysozyme is therefore out whatever crambin gives; the crambin comparison is still finished as written.
Growing search, 12 fresh crambin sets: solved 24_11 0.74, 24_12 0.77, 24_13 0.78, 24_16 0.76, 20_13 0.67, 20_16 0.74; not 24_14, 24_15, 20_11, 20_12, 20_14, 20_15 (0.05 to 0.09). 6 of 12. Scrambled proteinase K A: 0.01.
Controls, same time: 24_11 A 0.74, B 0.74; 24_12 A 0.78, B 0.77; 24_13 A 0.77, B 0.77. All solved, so the largest possible lead is 3: **CLEAR WIN IMPOSSIBLE, stopped by the rule. Lysozyme not run.** Controls were not run on the other nine sets, and scrambled crambin copies were not run, as no win is claimed.

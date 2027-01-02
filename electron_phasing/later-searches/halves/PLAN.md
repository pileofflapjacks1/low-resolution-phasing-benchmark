# Do the two halves of proteinase K collection B give the same map? Rules, written before any run (2027-01-02)
Data already in hand. NOT BLIND: the structure is known. No search reads it.
Halves as fixed on 2026-12-26: half 1 = w1 w12 w13 d4 c5 a3 a6 a8 b6 (9 series), half 2 = w3 w32 w33 d5 b7 a4 a7 a9 b2. They share no image series, and tilts of one lamella stay in one half. [WRONG for c5 and d5, see the log]
Half 2 is done (score-fix): seeds 91 and 92, and a longer cooling from each.
1. Half 1: the same preparation (authors' weights), 1,024 reflections, version A, seeds 91 and 92, at most 4,096 starts each. Version B, seed 81, at most 4,096, only if neither seed is recognised. Scrambled control, version A, seed 91, 4,096 starts.
2. Then the same longer cooling (pol.py) from each recognised answer.
3. Comparison without the structure: correlation of the two maps on shared searched reflections, best of the four allowed origins. The answer used for each half is the one with the highest corrected score G after the longer cooling.
   PASS = half 1 recognised and agreement at least 0.5. 0.3 to 0.5 = same solution but not a pass. Under 0.3 = FAIL.
   Controls, same comparison: 64 scrambled answers of half 1 against half 2, and half 1 against the mirror image of half 2.
   Expectation: half 2 matches the structure at about 0.68, so if half 1 is similar and errors are independent, about 0.45 to 0.55. A narrow miss is quite possible.
4. Only then is half 1 compared with 7SKX.
Limit known beforehand: both halves use the same crystal form, software and weights formula, so a shared systematic error is not excluded.
## Log
- Half 1 recognised after 1,024 starts with both seeds (leads 12.2 and 7.2; 7 and 10 of the best 64 starts agree). Answers saved with checksums.
- VERDICT before the structure was used: the answers of highest G after the longer cooling (half 1 seed 92, half 2 seed 92) agree at 0.82 on 716 shared reflections, mean phase difference 24 degrees; mirror image 0.19. PASS (0.5 needed). Before the cooling the pairs agree at 0.68 to 0.71. Scrambled search still running.
- Scrambled search finished: nothing recognised in 4,096 starts. Half 1 against 7SKX: see RESULTS.md. Small departure: that comparison ran before the scrambled search ended; the verdict was already written.
- 2027-01-02, after an agent review: series c5 (half 1) and d5 (half 2) come from the same crystal, so the statement above that one lamella stays in one half is WRONG for it. The reviewer repeated half 1 without c5 (seed 321): agreement 0.75 after cooling. Added now, written before running: a second seed (322), the same cooling, and a scrambled search (seed 321, 4,096 starts), all without c5. Same rule: 0.5. All of them are reported whatever they show.
- Without c5: seed 322 recognised in 1,024 starts, lead 7.5; after cooling 0.78 against half 2 (seed 321: 0.75). Scrambled: nothing in 4,096 starts. PASS.

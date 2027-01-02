# Two halves of proteinase K collection B give the same map (2027-01-02, corrected after an agent review the same day)
**PASS, with one correction.** Two halves of 9 image series each, none in common, were solved separately from random phases. Their maps agree at **0.82** on 716 shared reflections. The rule, written first, asked for 0.5. But one crystal had been recorded in both halves. **Without it in half 1 the agreement is 0.75 and 0.78** (two seeds), still a pass. The comparison uses no known structure.

| Half 1 against half 2 | All 9 series | Without series c5 (the shared crystal) |
|---|---|---|
| Maps agree, after the longer cooling | 0.82 (other seed pairs 0.76 to 0.81) | 0.75 and 0.78 (against the weaker half 2 answer 0.71 and 0.73) |
| Before the longer cooling | 0.68 to 0.71 | 0.57 to 0.63 |
| Shared reflections | 716 | 709 |
| Mean phase difference | 24 degrees | 30 and 27 degrees |
| Mirror image | 0.19 | 0.16 and 0.20 |
| Scrambled half 1, 64 answers | mean 0.04, largest 0.14 | mean 0.05, largest 0.14 |
| Half 1 recognised | 1,024 starts, seeds 91 and 92, leads 12.2 and 7.2, 7 and 10 of the best 64 agree | 1,024 starts, seeds 321 and 322, leads 4.7 and 7.5, one start each |
| Scrambled search | nothing in 4,096 starts | nothing in 4,096 starts |
| Half 1 against 7SKX, before / after cooling | 0.77 and 0.76 / 0.78 (seed 92) | 0.64 and 0.59 / 0.71 and 0.71 |

Half 2 against 7SKX: 0.58 and 0.59, and 0.67 and 0.68 after the longer cooling. It was recognised on one start per seed, with leads of 4.5 and 3.3 where 3 is needed.
By kind of reflection (reviewer): 0.78 on the 626 with free phases, 0.94 on the 90 restricted ones, 0.76 without the 72 strongest.

The same test failed on 2026-12-26 (0.12), with our own weights, the old score and 256 starts, because half 2 was not solved.

## Limits
- **A shared crystal.** Series c5 (half 1) and d5 (half 2) have the same orientation within 1.4 degrees at every angle; the next closest pair is 13 degrees apart. They hold about a quarter of each half's spots. The plan said this could not happen. The test without c5 was added after the result.
- Not blind: the structure was known, the whole collection had been solved, and the method was improved after the first failure.
- The structure had also been used earlier to find that one camera format stores mirrored images (12 of the 18 series). The space group was given.
- The longer cooling was added for half 2 after its first comparison with the structure.
- The halves share part of their errors: where both are badly wrong, they are mostly wrong the same way. Agreement does not prove every phase right.
- The search used here (version A) failed its own test on lysozyme (see score-fix).
- Only the best-linked reflections searched in both halves, at 3.0 A. Not a complete map.
Checked by one AI agent, which recomputed the numbers with its own scripts and reran one search of half 1 (seed 123, 0.80 against half 2).
Files: PLAN.md (rules, log), answers/ (checksums), code/, logs/.

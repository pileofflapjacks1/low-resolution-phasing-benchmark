# Lysozyme, fuller measurements and 16,384 starts: NOT SOLVED (2026-12-29 to 30, Pacific)
**No solution was recognised, and the known structure confirms the best answer is wrong. The signal in these four crystals is too weak; more starts cannot help.**

This test replaces the earlier condition that the growing search had to win first (it did not win). It is not a fully fresh test: the same four crystals were searched once before, with 256 starts at each of two sizes, without success.

| | Real | Scrambled |
|---|---|---|
| Starts | 16,384 | 16,384 |
| Best score / median | 5,768 / 5,654 | 7,123 / 6,996 |
| Best 8 answers that agree (3 needed) | 1, the winner itself | 1 |
| Lead over the next answer (3 spreads needed) | 0.4 | 0.1 |
| Recognised without the structure | no | no |
| Map correlation with known lysozyme | 0.00 (0.5 needed) | not judged |

(Real and scrambled scores are not on the same scale; compare each only with its own median.)

**Why:** starting from the right phases, the search settles at 5,652 to 5,681 (median; best 5,707), which is where ordinary false answers sit (median 5,654; best 5,768). Even an unlimited search would pick a wrong answer.
**Fuller measurements did not help here:** 2,596 families instead of 1,400 and 685,437 links instead of 309,104, but the right answer still does not lead. On proteinase K A the same change raised the lead from 6% to 17%.
**The number of starts was not the problem:** 16,384 would find anything as rare as 1 in 5,500 with 95% certainty; solved sets needed 1 in 170 to about 1 in 2,000.
**Rehearsal:** the same program recognised crambin (24 crystals) as solved and its scrambled copy as not solved.

One rule was added after the first rehearsal and before any lysozyme run (a lone winner also counts if it leads by 3 spreads). It made passing easier, not harder. Settings, rules and log: PLAN-LAST-TEST.md.
No further runs on these crystals. Lysozyme needs more good crystals.

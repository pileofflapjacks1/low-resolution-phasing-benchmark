# Second blind test: granulin. Result, 2026-12-31
**NOT SOLVED, and no claim was made.** Both searches settled on the same answer; it broke the pre-written rule against a known false answer, and the opened structure (PDB 5G0Z) shows it is wrong (map correlation 0.04 and 0.04; 0.5 needed).

| Step | Result |
|---|---|
| Images | 31 crystals, 6.4 GB, all checksums right |
| Usable crystals | 29 of 31; 50,941 spots to 3 A, 4 to 15 good half-degree images each |
| Choice between the two indexings | agreement 0.59 to 0.79 against about 0.05; all 200 random starts gave the same choice. Amplitudes match the opened structure at 0.77 in one overall setting, 0.29 in the other |
| Misfit R of the preparation | median 0.30 (solved lysozyme 0.28) |
| Search, seed 71 / 72 | same answer repeated after 2,048 / 3,072 starts, lead 0.0 / 0.5 spreads; the seeds agree at 0.75 |
| Rule 5(d), all phases nearly equal | 0.47 / 0.54, limit 0.5: broken, so NO CLAIM (recorded before opening) |
| Scrambled control | not recognised in all 16,384 starts |

## After opening
- **The phase signal is there:** the right phases score 22.5 random spreads on the 1,024 search reflections and 31 on all of them; scrambled -1.5. It is the fifth protein where the effect shows. The images need the mirrored setting (opposite sign otherwise).
- **It is too weak to solve:** right phases settle at 1,349, ordinary wrong answers at 1,389 +- 13, the repeated false answer at 1,457. More starts cannot help. Solved lysozyme had 34.5 and settled 15.6 spreads ahead.
- Scaling by the square root of the data, about 2.4 to 2.9 times more crystals would be needed: 70 to 85 like these. An estimate; earlier estimates of this kind were too hopeful.

## A trap worth knowing
In this symmetry the search has a false answer in which most phases are nearly equal. It passes "several starts agree", "two seeds agree" AND a clean scrambled control. Only the extra check, added after a practice run on fake data, caught it.
Cause, measured on the granulin data and on fake data: the score adds up agreement between predicted and observed changes but does not charge for predicting very large changes, and nearly equal phases predict large ones (1,468 against 584 for the right phases; on fake data 37,077 against 13,428). A least-squares score removes the false answer's advantage, but the right phases still do not win here.
The solved proteins (crambin, proteinase K, lysozyme) were each compared with a known structure, so they are not affected.

## Limits
- The check that the search can solve this symmetry at all did NOT succeed: strong fake data (45 crystals, strength 22 on 1,024) also ended in the false answer. So this test does not show how the method would do with enough good data in I23.
- Expected odds were cut from one in three to one in twenty in the practice run, before the images were opened. The first figure came from a simulation that skipped the preparation step.
- Departures: rule 5(d) was tightened before any real weights existed; the structure was opened while the scrambled run was still going, after the verdict was recorded.
Files: PLAN.md (rules and log), LOCKED-PROGRAMS.txt, answers/ (with checksums), logs/, code/.

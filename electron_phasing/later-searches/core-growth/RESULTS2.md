# Growing search on crambin: result (2026-12-29, Pacific)

> **CORRECTED by RESULTS3.md: the growing search is not better than the ordinary one at equal computer time, also on proteinase K A.**
**The cause was found and fixed, and the frozen method now solves crambin sets it used to miss. The pre-written rule still failed (1 counted set of 4, 2 needed), so lysozyme was not run.**

Map correlation of the answer picked by score alone; 0.5 or more counts as solved. Seed 1 unless stated.
| Set | Growing search, frozen | Ordinary, 256 starts | Ordinary, 2,048 starts (about the same machine time) |
|---|---|---|---|
| Crambin 24 crystals, draw 2 (used for the fix) | **0.79**, seeds 1 and 2 | 0.10 | 0.65, 1 right start |
| Crambin 24, draw 1 (used for the fix) | 0.07 | 0 right starts (weekly round 1) | not run |
| Crambin 20, draw 2 (check) | **0.70** | 0.15 | 0.50, 1 right start |
| Crambin 24, draw 3 (check) | **0.80** | 0.81, 1 right start: does not count | 0.81, 18 right starts |
| Crambin 24, draw 4 (check) | 0.15 | 0.08 | not run |
| Crambin 20, draw 3 (check) | 0.06 | 0.08 | not run |
| Proteinase K A, 3,000 families | **0.85**, 20 degrees, seeds 11 and 12 | 0 of 1,280 starts in all | |
| Four check sets, scrambled | 0.06 to 0.11 | | |

## What was wrong
1. Each step warmed candidates to a temperature where even the right answer melts on crambin. The temperature is now set from the data, with no known phases: hold where random starts reach 70% of their settled score.
2. The last step was scored before it had settled.
3. The first reflections are now picked with the older ordering.
Also, right crambin answers stand out only above about 600 reflections (300 for proteinase K), so more candidates must be kept for longer.

## What it means
- On crambin the growing search is NOT clearly better than the ordinary one given equal time: the ordinary search also reached all three solved sets, though barely (one start in 2,048 on two of them). This corrects the impression that those sets were out of its reach.
- The clear gain is proteinase K A: four solves with two versions of the method, against none in 1,280 ordinary starts (somewhat more machine time than one growth run).
- A useful sign that needs no known structure: in every crambin solve all of the final 256 candidates agreed with the winner; in every failure and scrambled run at most 16% did. On proteinase K seed 11 only 25% agreed, although the answer was right and far ahead by score. Noticed afterwards, so it needs its own test.

## Cautions
Known proteins, open test. The check sets are other random draws from the same 40 crystals of image set 1, so they overlap. Few sets, one seed each. The sixth setting was not used. In diagnosis known phases were used.

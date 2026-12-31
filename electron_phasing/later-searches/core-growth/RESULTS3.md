# Equal-time comparison: the growing search is not better (2026-12-29, Pacific)
**Given the same computer time, the ordinary search solves proteinase K A too, and the first three crambin sets we compared. No clear win, so the work on this search stops and lysozyme was not run.**

| Set | Growing search | Ordinary A (as before) | Ordinary B (same reflections and temperature rule as growing) |
|---|---|---|---|
| Proteinase K A, 3,000 families, 866 s | 0.85, 0.85 (two runs) | 0.85, 8 right of 5,440 starts | 0.85, 4 right of 5,440 |
| Crambin 24 crystals, draw 11 | 0.74 | 0.74, 4 right | 0.74, 13 right |
| Crambin 24, draw 12 | 0.77 | 0.78, 8 right | 0.77, 10 right |
| Crambin 24, draw 13 | 0.78 | 0.77, 6 right | 0.77, 11 right |
| Crambin 24 draw 16, 20 draws 13 and 16 | 0.76, 0.67, 0.74 | not run | not run |
| Six other crambin sets | not solved | not run | not run |

The crambin controls had about 300 s and 3,000 to 3,800 starts each; right starts are counted among the best 512. The rule asked for a lead of at least 4 sets, which became impossible after three.

## Corrections to RESULTS.md and RESULTS2.md
- "Growth was needed to solve proteinase K A" is WRONG. The fuller weights (3,000 families) and more starts are enough: about 1 start in 900 is right, one every 2 to 4 minutes. The 1,280 failed starts quoted before would miss it about one time in four.
- The claim there that 1,280 starts took more machine time than a growing run is also wrong: at the measured 6 starts a second they take about 3.5 minutes, no more than one growing run (2.5 to 7 minutes).

## What stands
- Proteinase K A, a second image collection of that protein, IS solved from random phases (0.85 against the refined reference, 20 degrees; scrambled 0.01). With the original 1,400 families the growing search failed; the ordinary one has not been given thousands of starts there.
- Crambin is solved from random phases with 20 to 24 crystals in 6 of 12 fresh draws. Earlier work with 256 starts suggested about 30 crystals. The draws share the same 40 crystals.
- Not decided: whether growing helps on the hardest sets (24 draw 16, 20 draws 13 and 16), as the comparison stopped by rule.
- Lesson: 256 or 1,280 failed starts do not show that a set is out of reach. Compare at equal time.

Known proteins, open test, one seed per run.

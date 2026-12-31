# Growing from small groups of reflections: result (2026-12-29, Pacific)

> **CORRECTED by RESULTS3.md: the growing search is not better than the ordinary one at equal computer time, also on proteinase K A.**
**Proteinase K collection A, never solved before, is now solved from random phases. The method does not carry over to the unsolved crambin sets, so by the rule lysozyme was not run.**

| Set | Answer picked by score alone: map correlation with known structure | Verdict |
|---|---|---|
| **Proteinase K A, 3,000 families, seed 2** | **0.83**, phase error 22 degrees, 141 to 201 s on 4 cores | solved |
| **same, seed 3** | **0.83**, 22 degrees, 188 s | solved |
| same, scrambled, seeds 1 and 2 | 0.04, 0.06 | not solved, as it should be |
| same weights, ordinary search (earlier rounds) | 0 of 1,280 starts | not solved |
| Proteinase K A, original 1,400 families | 0.00 | not solved |
| Proteinase K B, half 1 | 0.64, 38 degrees | solved (ordinary search: 1 or 2 of 256 starts) |
| Proteinase K B, half 2 | -0.04 | not solved |
| Crambin, 24, 24 and 20 crystals | 0.05, 0.10, 0.14 | not solved |

## How it works
1. Choose the most strongly linked reflections, by link strength only.
2. Make 51,200 random answers for the first 64, keep the best 8,192.
3. Add reflections in steps of about 30%, two tries per candidate, keep the best by score, down to 256 at the end.
Single small groups never stand out: right ones look like wrong ones up to about 300 reflections. The right family emerges from the crowd between 300 and 500. That is why keeping thousands matters.

## Both parts were needed
More families (3,000 instead of 1,400, from weekly round 1) made the right answer win; growing in steps made it reachable. Neither did it alone.

## Cautions
- Same protein and same known fold as collection B, solved earlier. This is a second image collection, not a new protein.
- The method was developed on this set with two trial runs (one seed) before being frozen; seeds 2 and 3 confirm it on the SAME data, not on independent data.
- The known structure judged the answers and was used in gate 1. It was not used to choose any answer, reflection or setting value directly, but I saw the correlations while choosing.
- 0.83 is against a reference refined against these same amplitudes. Against the deposited 7SKX as published it is 0.69.
- No atomic model was built.
- On crambin the final answers score below what the ordinary search reaches (3,528 against 3,990 on the first set), so growth loses good candidates there. The reason is not known.

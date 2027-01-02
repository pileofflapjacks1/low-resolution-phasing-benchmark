# Corrected score: results (2026-12-31 to 2027-01-01)
**Proteinase K, second half of collection B (9 sweeps, 3.0 A), previously out of reach, is solved from random phases.** Not blind: the structure was known, and the full collection had already been solved. Exploratory: see "Rule broken".

## Was the score the problem?
Lead of the right phases over random starts, in spreads:

| data | old score | corrected |
|---|---|---|
| lysozyme, 4 crystals | 15.0 | 18.2 |
| proteinase K A | 10.2 | 41.7 |
| proteinase K B, second half | 0.9 | 13.7 |
| papain | -2.4 | 1.2 |
| granulin | -3.7 | -0.5 |

## Searches from random phases (1,024 reflections)
Version A follows the corrected score throughout. Version B is the old search with a corrected final polish and ranking.

| data | version | result |
|---|---|---|
| proteinase K B, second half | A, seed 91 | recognised in 1,024 starts, lead 4.5, map correlation 0.58 |
| same | A, seed 92 | recognised in 3,072 starts, lead 3.3, map correlation 0.59 |
| same, scrambled | A | nothing in 4,096 |
| same | B | nothing in 8,192 |
| lysozyme | B | recognised in 1,024 starts, lead 11.0, map correlation 0.78 |
| lysozyme, scrambled | B | nothing in 3,072 (stopped early) |
| lysozyme | A | nothing in 4,096 |
| papain | A | nothing in 4,096 |
| fake granulin, 0.15 of the real noise | A | recognised in 4,096 starts, lead 24, phase agreement 0.95, 12 degrees |
| same, scrambled | A | nothing in 4,096 |
| fake granulin, 0.3 of the real noise | B | nothing in 4,096 (A: only 2,304 short tuning starts, nothing) |
| granulin, real | none | right answer does not lead, so not searched (rule 4) |

A longer cooling from the two proteinase K answers, without the structure, gives 0.67 and 0.68 (29 degrees); they agree with each other at 0.83. This step was added after the comparison with the structure. The best possible with these amplitudes is 0.87. Map correlations are against 7SKX. The right phases score 34 random spreads on the old score (1,024 reflections, 7SKX).

## Rule broken
Rule 2 said the correction is not adopted unless lysozyme is solved within 4,096 starts. Version A failed that, and version B passed. So version A is not a replacement for the old search, and the proteinase K result, which came from A, is exploratory. Neither version solves everything; running both is the sensible procedure, but that has not been tested on a fresh protein.

## Limits
- Corrected after review: numbers against a second reference were removed. That reference was refined on collection A, which packs differently, not on these measurements.
- The lead table used 112 random starts where the rule asked for 128. The granulin row comes from the same program, but its log was not kept.
- An earlier, slower version A run on lysozyme (seed 81, 2,048 starts) also found nothing.
- Papain's lead of 1.2 does not make it solvable: the best random start scores higher than the right phases.
- In each solved case recognition rests on one winning start far ahead of the rest, not on several starts agreeing.
- Granulin's symmetry: the search can work there, but the fake data had noise 0.15 of the real level, about what 40 times more data would give. At 0.3 it was not solved. For the fake data "map" agreement was judged by phase agreement weighted by amplitude.
- Granulin and papain remain unsolved, and for both the signal is the limit.

# The authors' data preparation on lysozyme, papain and proteinase K (2026-12-30)
**Lysozyme is solved from random phases.** Two runs with different random starts were recognised without the known structure, agree with each other (0.98), and match it (map correlation 0.76, phase error 27 to 28 degrees). Scrambled data gave nothing in 4,096 starts. This is exploratory, not blind.

## Signal (rule: lead of 5 or more, right answer beats the best of 256 random starts, map correlation 0.5 or more, scrambled below 2)
Lead = how far the right answer scores above random starts, in spreads of the random starts.

| Set | Lead, authors' preparation | Lead, ours | Scrambled | Verdict |
|---|---|---|---|---|
| Lysozyme, 4 crystals | 15.6 | 0.4 | -5.1 | PASS |
| Papain, 12 crystals | -2.9 | -3.1 | -3.7 | STOP |
| Proteinase K B, second half | 0.0 | 1.4 | -4.5 | STOP |
| Proteinase K A (comparison only) | 15.5 | 15.1 | -4.1 | SAME |

## Searches from random phases (added after the signal, each with its own plan)
| Set | Starts until recognised | Right starts | Map correlation | Phase error |
|---|---|---|---|---|
| Lysozyme, seed 51 | 3,072 | 1 | 0.76 | 27 |
| Lysozyme, seed 52 | 1,024 | 2 | 0.76 | 28 |
| Lysozyme, scrambled | not in 4,096 | 0 | 0.09 | 83 |
| Proteinase K A, seeds 61 and 62 | 1,024 each | 8 and 2 | 0.69 | 29 |
| Proteinase K A, scrambled | not in 4,096 | 0 | 0.02 | 89 |

## What this corrects
- My verdict on these lysozyme crystals, "the signal is too weak, more starts are useless", was wrong. Our own data preparation was losing the signal. The crystals are good enough.
- Papain and the second half of proteinase K B stay out of reach with either preparation.
- The authors' preparation helps some sets a great deal (crambin, lysozyme) and others not at all. I do not yet know which step makes the difference.

## Departures and cautions
- My search program held some restricted reflections to the wrong pair of values. Found after the first lysozyme and papain numbers (11.9 and -3.2), repaired once, everything measured again. Crambin is unaffected.
- The task was signal only. The lysozyme search was my own addition after it passed.
- The lysozyme images had been searched twice before without success, their orientation was chosen with the known structure, and the signal check used the known structure just before the search.
- Unit cell and symmetry were given. Resolution 3.0 A, 1,024 best-linked reflections. No atomic model was built from the map.
- The scrambled control for the ordinary search on proteinase K A had been missing until now. The 0.01 quoted earlier came from the growing search.

## After an independent agent review (2026-12-31)
The solutions hold: recomputed with a separate script, and all four real searches rerun with every start kept (1 of 3,072, 2 of 1,024, 8 of 1,024 and 2 of 1,024 right). The phase errors above weight by multiplicity x observed x calculated amplitude. Weighted by observed amplitude only, as in the earlier proteinase K work: lysozyme 30.4 and 30.7 degrees; proteinase K A 33 degrees against 7SKX and 22 against the refined reference.

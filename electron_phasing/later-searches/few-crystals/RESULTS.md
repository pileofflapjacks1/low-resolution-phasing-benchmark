# How few crambin crystals are enough? (2026-12-30)
**With thousands of random starts, crambin is solved from random phases in all five subsets of 20 crystals from one image set, and of 28 from the other. Some subsets of 12 crystals work. None of 8 did.**

| Crystals | Image set 1: solved | 95% range | Image set 2: solved | 95% range |
|---|---|---|---|---|
| 8 | not run | | 0 of 5 | 0 to 43% |
| 12 | 0 of 5 | 0 to 43% | 2 of 5 | 12 to 77% |
| 16 | 0 of 5 | 0 to 43% | 2 of 5, and 1 more right but not recognised | 12 to 77% |
| 20 | 2 of 5, and 1 more right but not recognised | 12 to 77% | 5 of 5 | 57 to 100% |
| 24 | 3 of 5 | 23 to 88% | not run | |
| 28 | 5 of 5 | 57 to 100% | not run | |

Solved = recognised without the known structure (several starts give the same answer, or one leads clearly) AND map correlation at least 0.5 with 9PIS. Up to 4,096 starts, stopping once recognised. Solved answers had correlations of 0.51 to 0.81. No wrong answer was recognised as a solution, and none of four scrambled copies was solved.

**The two image sets differ:** set 2 needs roughly 8 fewer crystals. There is no single number that holds for "crambin".

## Why the other 24 subsets failed
- **20 had too little signal:** the right answer scored below the best wrong one, so more starts would not help. This is every failure at 8 crystals, at 12 and 16 of set 1, and 5 others.
- **4 were a search failure:** the right answer scores highest but 4,096 starts did not find it (set 1: one at 20, two at 24; set 2: one at 12, by a small margin). More starts might solve these.

## A change made during the test
The plan used our own data preparation. It solved 1 of the first 6 subsets. On the same 24 crystals the right answer led random ones by 2.0 spreads with our preparation, 16.8 with the preprint authors' (rebuilt from only those crystals), and 21.4 with the authors' using scales from all 40. So **the authors' preparation is much better than ours on crambin**, and I switched to it for all 45 subsets, keeping the same subsets. The table is therefore the authors' preparation with our search. Our proteinase K, lysozyme and papain results all used our own preparation. Whether the authors' would change them is not tested.

## Cautions
One 46-residue protein, known structure, 2.0 A. Subsets of the same 40 or 31 crystals overlap, so the five are not independent, most of all at 28 of 40 and 20 of 31. Which crystals are usable and which of two indexings applies was decided with all crystals. Five subsets give wide ranges. The switch of preparation came after seeing weak results.

## Correction after an independent agent review (2026-12-31)
19 subsets had too little signal, not 20. In set 2, 16 crystals, subset 4, the answer counted as "best wrong" was itself partly right (map correlation 0.45). The best unrelated answer there scores 4,015, below the right one (4,034). Set 1, 12 crystals, subset 1 is close to a tie. Set 2, 12 crystals, subset 1 is solved only just (0.51; 0.49 if weighted by multiplicity).

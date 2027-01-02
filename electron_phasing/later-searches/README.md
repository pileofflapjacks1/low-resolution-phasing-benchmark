# Later searches (29 December 2026 to 2 January 2027)

More random starts, and weights from the preprint authors' own program. **Not blind, except granulin.** Reviewed by one AI agent (`review/REVIEW.md`), by no human. `corrected-score/`, `granulin-blind-test/` and `halves/` were added on 2 January 2027 and reviewed by another agent (`review/REVIEW-2.md`).

| Test | Outcome |
|---|---|
| Lysozyme, second image set (Zenodo 15527919, 4 crystals), our weights | Not solved, 16,384 starts |
| Same images, authors' weights | Solved twice from random phases: map correlation 0.76, phase error 30 to 31° (scrambled 0.09) |
| Proteinase K, collection A, our fuller weights | Solved, about 1 start in 900 |
| Same, authors' weights | Solved, 10 of 2,048 starts right (scrambled 0.02) |
| Proteinase K, collection B, second half, authors' weights | Failed the signal check at first. Solved twice from random phases with a corrected score: map correlation 0.58 and 0.59, phase error 37 to 38° (scrambled 0.04) |
| Same collection, two halves solved separately | Maps agree at 0.82, or 0.75 and 0.78 without a crystal found in both halves (scrambled at most 0.14). Second attempt |
| Papain (12 crystals) | Failed the signal check with both kinds of weights. Later searched with the corrected score, 4,096 starts: not solved |
| Granulin (31 crystals), blind test | Not solved, no claim made: map correlation 0.04 (scrambled 0.04) |
| Crambin, fewer crystals, up to 4,096 starts | Set 1: 2, 3 and 5 of 5 subsets solved at 20, 24 and 28 crystals. Set 2: 2, 2 and 5 of 5 at 12, 16 and 20 |
| A search that grows small groups of reflections | No better than the ordinary search in equal time |

| Path | What |
|---|---|
| `authors-prep/` | Lysozyme, papain and proteinase K with the authors' weights: rules, signal checks, searches |
| `few-crystals/` | Crambin by number of crystals. `log-own-software.txt` is the first part, before the switch of weights |
| `core-growth/` | The growing search, and the equal-time comparison that ended it |
| `lysozyme-second-set/`, `papain/` | Processing, rules and results with our own weights |
| `corrected-score/` | A score that charges for predicting large changes: rules, code, logs, the two proteinase K answers. Its new search solved proteinase K but missed lysozyme, so it failed its own adoption rule |
| `granulin-blind-test/` | Rules written before the download, program checksums, log, answers. The forecasts in `CANDIDATES.md` were too hopeful |
| `halves/` | The two halves of collection B compared: rules, log, answers, and the repeat without the shared crystal |
| `modules/` | Shared modules that the search scripts import |
| `review/` | The agent reviews and what was changed after them |

The plans are working notes. Sentences on who asked for a run were removed; nothing else was. File dates cannot prove that a plan was written before its run.
Verdicts in `lysozyme-second-set/` and `core-growth/` that call the lysozyme signal too weak were later overturned by `authors-prep/`.
The weights come from [SSpence](https://github.com/Martynowycz-Lab/SSpence) (MIT), imported and not copied here. `fixbase.py` relabels reflections with restricted phases, which our search held to the wrong pair of values when first given these weights.
Lysozyme images: Vlahakis, Flowers and Rodriguez, [Zenodo 15527919](https://doi.org/10.5281/zenodo.15527919), CC BY 4.0. Granulin images: Waterman, Buijsse, Kotecha and Yu, [Zenodo 4327580](https://doi.org/10.5281/zenodo.4327580), CC BY 4.0. Papain images: [Zenodo 14876608](https://doi.org/10.5281/zenodo.14876608).
Saved answers and weight files are not included because of their size, except those in the `answers/` folders of `corrected-score/`, `granulin-blind-test/` and `halves/`.

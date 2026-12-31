# Agent review of the later results, 31 December 2026
A separate AI agent checked the new claims against the logs, code and saved answers.

**Recomputed with its own script:** lysozyme answers 0.762 and 0.758, agreeing with each other at 0.98, other hand 0.14, scrambled 0.089; proteinase K A 0.689 and 0.690, scrambled 0.014. It reran the four real searches in full: 1 of 3,072, 2 of 1,024, 8 of 1,024 and 2 of 1,024 starts were right. It found no use of the known structure in the search or the weights. Outside choices: image orientation (chosen with the structure), cell, space group and atom composition (given).

**Found and corrected**
- "Three of three proteins" hid papain, which failed the signal check.
- "Better images" credited the wrong cause: what changed was the preparation of the weights.
- Phase errors used another weighting than the older proteinase K figures. With the older one: lysozyme 30 and 31° (not 27 and 28), proteinase K A 33° against 7SKX and 22° against a refined reference (not 29).
- Proteinase K A strengths are 30 and 35, or 44 and 54 with a refined reference.
- 19 crambin subsets had too little signal, not 20. In one, the "wrong" answer was partly right (0.45).
- The switch to the authors' weights during the crambin test, after weak results, was not mentioned.
- Crambin subset 1 at 24 crystals was not given the 2,048-start search.

**Only read, not recomputed:** the leads of 0.4 and 15.6 spreads, the scrambled searches, "1 start in 900", and 0.50 and 0.65 for crambin subset 2.
**Could not be verified:** that the plans were written before the runs, beyond file dates and what the logs say.

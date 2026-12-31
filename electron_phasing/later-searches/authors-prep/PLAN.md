# The preprint authors' data preparation on proteinase K, papain and lysozyme: signal only
Written 2026-12-30, before any signal with this preparation was computed for these proteins. No download, no phase search. All data are spot tables already on the machine.
**These are not blind tests.** The known structures and earlier searches have been used on all these sets. Any later success on them is exploratory.

**Sets (same crystals, same spots and same image orientation as before):**
- Proteinase K collection A, 7 series; collection B second half, 9 series (the half never solved). P43212, 3.0 A.
- Papain, 12 series, P212121, 3.0 A.
- Lysozyme Apollo, 4 series, P43212, 3.0 A.
**Preparation:** the authors' program as for crambin (`auw.py`), all measured families, their own defaults, nothing tuned. Formula, space group and common cell are supplied. Our exported tables carry the counting variance already and hold only spots at least 90% recorded.
**Measure, the same for their weights and ours:** the 1,024 best-linked reflections. "Lead" = median settled score of 32 starts from the right phases, minus the median of 256 random starts, in spreads of the random starts. Also the classical strength of the right phases, and the map correlation after settling. Known structures: 7SKX as published, papain and lysozyme models placed as rigid bodies earlier.
On crambin (45 subsets), solved sets led by 2.3 to 12.4 and most by more than 4; no set that led by less than 2.3 was solved; some that led by 4 to 11 were still not solved with 4,096 starts. The best of 4,096 ordinary false answers sits near 3.5 to 4 spreads.

**Rules**
- **Papain, lysozyme, and proteinase K B second half (all unsolved):** PASS = lead at least 5, AND the settled right answer beats the best of the 256 random starts, AND its map correlation stays at least 0.5, AND the scrambled copy leads by less than 2. Pass means "worth one search", which is NOT run here. Otherwise STOP for that set.
- **Proteinase K A (already solved with our fuller weights):** no pass or stop, a comparison. BETTER if the lead is at least 1.25 times ours, WORSE if at most 0.8 times, otherwise THE SAME.
- If the program fails or its misfit is absurd on a set, that is reported; one repair of a plain fault is allowed and logged. No tuning towards signal.
Expected: papain and lysozyme improve, but only perhaps 1 in 3 for each to pass.

## Log
Rules and the crambin figures above were fixed before any signal was computed. Intensity fit only (no structure): misfit R per series, proteinase K A 0.16 to 0.36, B second half 0.24 to 0.57 (three series above 0.5), papain 0.24 to 0.50, lysozyme 0.26 to 0.34. Similar to ours. Families: 5,280, 5,168, 4,637, 2,596.
**Fault in my program, found after the first lysozyme (lead 11.9) and papain (-3.2) numbers:** reflections with restricted phases were always restricted to 0 or 180 degrees. In these space groups some are restricted to 90 or 270. Crambin's space group has none of those, so its results stand. Repaired by measuring each phase from its own allowed value (`fixbase.py`), a relabelling that leaves the strength of the right phases unchanged (34.5 and 25.1 before and after). All leads are measured again. This is the one repair allowed by the plan.

## Results of the signal check (after the repair)
| Set | Lead, authors' | cc after settling | Beats best of 256? | Scrambled lead | Lead, ours | Verdict |
|---|---|---|---|---|---|---|
| Lysozyme | 15.6 | 0.76 | yes (3,557 vs 3,339) | -5.1 | 0.4 | PASS |
| Papain | -2.9 | 0.36 | no | -3.7 | -3.1 | STOP |
| Proteinase K B, second half | 0.0 | 0.67 | no (4,077 vs 4,201) | -4.5 | 1.4 | STOP |
| Proteinase K A | 15.5 | 0.69 | yes (6,778 vs 6,744) | -4.1 | see sig file | comparison only |

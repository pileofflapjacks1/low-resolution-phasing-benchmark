# How few crambin crystals are enough? Design
Written 2026-12-30 (UTC), before any search. No download. The public paper and repo are not touched; corrected wording is drafted only.

**Data:** image set 1 (40 usable crystals) and image set 2 (31 kept crystals), 2.0 A, all processed earlier. Weights are built with our own software from ONLY the crystals in the subset (the paper's 20 to 28 crystal subsets partly used the authors' weights with scales from all 40). Remaining help from the full sets: which crystals are usable and the choice between the two possible indexings.
**Counts:** set 1: 12, 16, 20, 24, 28. Set 2: 8, 12, 16, 20. **Five random subsets at each**, drawn independently (seed [20261230, set, k, count]). Order: subset 0 at every count, then subset 1, and so on. All 45 are reported.
Subsets of the same 40 or 31 crystals overlap, more at high counts, so they are not fully independent.
**Search, frozen (`few.py`):** as the lysozyme test (`fin.py`): 1,024 best-linked reflections, 1,500 sweeps, temperature set from the data; one seed (43).
**Starts: up to 4,096**, checked every 512, stopping as soon as an answer is recognised. 4,096 starts find a rate of 1 in 1,370 with 95% certainty and 1 in 2,048 with 86%. The paper's failures had 128 to 256 starts.
**Recognised without the known structure:** at least 3 of the 8 best starts are the same answer (map correlation 0.7), or the winner leads the best start outside its group by at least 3 spreads.
**SOLVED = recognised AND map correlation of the top answer with 9PIS at least 0.5.** Also reported: recognised but wrong; right on top but not recognised.
**Reported:** solved out of 5 at each count and set, with a 95% range (Wilson). No single threshold is claimed.
**For each failure:** score of the settled right phases against the best false answer, to tell "too little signal" (right answer not on top) from "not found".
**Scrambled controls:** set 1 at 16 and 24, set 2 at 12 and 20 (subset 0), full 4,096 starts, no early stop.
**Wording rule:** if any count below 32 has at least 2 of 5 solved, the paper's statement that 20 to 28 crystals fail needs correcting; draft it.

## CHANGE after six subsets had been run (09:28 UTC, 2026-12-30)
Own-software weights, subset 0: set 1 at 24, 20, 16 and set 2 at 16, 12 not solved; set 2 at 20 solved (0.70). In the failures the right answer led random ones by only 1 to 3 spreads: too little signal.
Yesterday's crambin sets (authors' weights) led by 7 to 21. Test on the same 24 crystals (draw 12): our weights lead 2.0; authors' weights with scales from all 40 crystals 21.4; **authors' own preparation rebuilt from only those 24 crystals 16.8.** So borrowing from the other crystals mattered little; the authors' preparation is simply much better than ours on crambin. (The rebuilt program reproduces the earlier 20-crystal table: same 29,070 rows, 554,271 of 554,272 paths.)
The question is how few crystals are enough, so the MAIN ARM is now the authors' preparation (`auw.py`), from only the subset's own crystals, on the SAME 45 subsets, with everything else in the plan unchanged. The own-software runs stop here and are reported as they are.
This change was made because of weak results, so it is not a neutral one; the reason is measured signal, seen with known phases.
Set 1 table rows use the counting gain 55, as before.

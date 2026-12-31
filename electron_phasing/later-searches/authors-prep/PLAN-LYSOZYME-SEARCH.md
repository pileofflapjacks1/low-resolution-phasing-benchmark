# One lysozyme search with the authors' preparation
Written 2026-12-30, after the signal check passed (lead 15.6) and before this search. The signal plan stops at the signal; this is a new, separate step, because lysozyme met its rule and the search is easy to undo.
**It overturns my earlier statement** that these four crystals are used up and more starts are useless: that held for our own preparation only.
**EXPLORATORY, not blind.** The crystals were searched twice before without success; the image orientation was chosen with the known structure; and the signal check has just used the known structure.
**Data:** the four Apollo crystals, authors' preparation, all 2,596 families, 3.0 A (`ap/lysF.pkl`). No choice below was made by trying it on this set.
**Search, as for crambin:** 1,024 best-linked reflections, 1,500 sweeps, temperature from the data, seed 51, up to 16,384 starts, checked every 1,024, stopping once recognised.
**Recognised without the structure:** at least 3 of the best 8 starts agree (map correlation 0.7 over allowed origins), or the winner leads the best start outside its group by at least 3 spreads.
**SOLVED = recognised AND map correlation at least 0.5 with the placed 193L.** The answer and the recognition verdict are saved before the comparison.
**If solved:** a second run with seed 52, and scrambled data with the same number of starts as the longer of the two real runs, at least 4,096. The claim stands only if the second seed gives the same answer and scrambled data are not recognised.
**If not solved:** report, stop, no variants.

## Log
Seed 51: recognised after 3,072 starts (winner 3,558, next best 3,351, lead 11.9 spreads; 1 start of 3,072). Saved (sha256 a3005ccc...) and copied before the comparison. Then compared with placed 193L: map correlation 0.76, phase error 27 degrees, mirror image 0.14. Checks (seed 52, scrambled) follow.
Order note: the search was started while the proteinase K signals were still being measured.
Seed 52: recognised after 1,024 starts (2 right starts). Map correlation 0.76, 28 degrees; agrees with seed 51 at 0.98. Scrambled, seed 51, 4,096 starts: not recognised (winner 3,033 against a median of 2,984). **All conditions met: SOLVED, exploratory.**

# Second blind test: granulin (Zenodo 4327580). Rules written before the download, 2026-12-31
Known beforehand: record page, file list, the depositors' processing script (space group I23, cell 103.3 A, detector distance and beam hints per crystal, frame ranges), 248 residues. No structure of granulin, any polyhedrin or any granulovirus protein has been opened in this project, and none is opened before step 6.
Simulations used another protein (7SKX) in this cell.

## 1. Geometry and measurement
Software and settings as for lysozyme and papain: DIALS, detector fixed while beam and orientation follow the rotation, background "simple", box from spot size, spots within 22 A of the beam dropped, noisy-background spots dropped, resolution cut 3.0 A. Per-crystal beam centre, distance and frame hints may be taken from the depositors' script.
Choices may be guided ONLY by: share of spots indexed, spot position errors, agreement of symmetry mates, agreement between crystals, and the misfit R printed by the preparation. Never by phase strength, search results or a structure.
Frames: from the first to the last frame before the mean signal/noise of the 3 to 4 A spots falls under half of its value over the first three frames; at least 4 frames, at most 24.
## 2. Which crystals count
Indexes in the cubic cell (103.3 +- 1.5 A) with at least 40% of spots explained; after step 3, mean amplitude agreement with the other crystals at least 0.35. Everything passing is used, nothing else.
## 3. The two indexings
Chosen by resolve.py from agreement between crystals. A crystal whose chosen agreement does not beat the other choice by 0.05 is left out. If the overall choice is not reached by most random starts: STOP, reported as "crystals could not be put on one setting".
## 4. Weights
prep.py = the preprint authors' calibrate + angular_response + convert, all crystals, all families, 3.0 A, average protein composition; then fixbase.py. Scrambled weights from the same run.
## 5. Search (srch.py, unchanged from lysozyme except that I23 has one origin)
1,024 best-linked reflections, 1,500 sweeps, temperature from the data. Seeds 71 and 72, at most 16,384 starts each; scrambled weights, seed 71, 16,384 starts.
RECOGNISED = at least 3 of the best 8 starts agree at 0.7, or the lead is 3 spreads or more.
Blind claim made only if: (a) both seeds are recognised, (b) their answers agree at 0.7 or more, (c) the scrambled run is not recognised, (d) the winner is not the trivial answer (agreement with "all phases zero" under 0.5).
The claim or its absence, and the answers with checksums, are saved here and in project memory BEFORE step 6.
## 6. Opening the structure
PDB 5G0Z, then map correlation on the 1,024 reflections. The data alone cannot fix the hand or which of the two indexings the PDB uses, so all four combinations are compared and the best is taken, for the real AND the scrambled answers.
SOLVED BLIND = claim made and map correlation at least 0.5. Claim made and under 0.5 = FALSE CLAIM, reported as the headline. No claim = NOT SOLVED, whatever the comparison shows.
After that the signal of the right phases is measured to say why.
## 7. One test
One set of weights, two seeds. Repairs of outright faults (crash, wrong geometry shown by spot residuals) are allowed before the search and are logged below. After the first real search has started nothing upstream changes. Anything later is reported as not blind.
Expectation written now: about one in three.
## Log
- 2026-12-31 20:58 UTC rules saved; download starts while the search program finishes its practice run on fake data. Images are not opened until the programs are saved with checksums.
- 2026-12-31 21:27 UTC programs locked (LOCKED-PROGRAMS.txt), images still unopened.
  Practice on fake data (protein 7SKX in this cell, 28 crystals x 8 degrees): indexing step 28 of 28 right, twice. But the whole chain gives a strength of only 11 (1,024 reflections) at realistic noise, against 24.5 for fake lysozyme through the same chain (the real lysozyme gave 34.5). Scaled the same way, granulin would reach about 16, where solved cases had 30 or more. My earlier "36 to 44" came from a simpler simulation that skipped the authors' preparation. REVISED EXPECTATION: about one in twenty, not one in three. One setting tried to improve it (the crystal-by-reflection term, 0.24 to 0.02) changed nothing (10.9 to 11.3), so the preparation stays as it was for lysozyme.
  Fake data at low noise (strength 17 to 20) was not solved in 1,024 starts. A strong fake set is run next only to show that the search program works in I23.
- 2026-12-31 21:49 UTC, before any real weights or search: strong fake data (effects 2.5 times stronger than real) made the search "recognise" a WRONG answer: 5 of the best 8 starts agreed, map correlation with the fake truth 0.000, agreement with "all phases 180 degrees" 0.77. In I23 "all phases equal" is a possible false answer; in the earlier space groups it is not. The recognition rule alone is therefore not safe here. Rule 5(d) is tightened: agreement with all phases 0 OR all phases 180 must be under 0.5 in size. The search program itself is unchanged (it already prints this number).
  Geometry facts: rotation axis +x (the other direction doubles the rotation error), images summed 2x2, 8.7 counts per electron, cell kept cubic because the wedges are short, spots kept to 0.3 frame from the ends instead of 1.5 frames (each crystal has only 4 to 15 good images).
- 2026-12-31 21:57 UTC measurement finished: 29 of 31 crystals pass rules 2 and 3 (agreement 0.59 to 0.79 against about 0.05 for the wrong indexing; all 200 random starts reach the same choice). Out: 14 and 15 (too few spots). Beam centre shifted for 06, 27, 30 by indexed count. Second lattices (07, 08) not used. Weights next.
- 2026-12-31 22:05 UTC seed 71 'recognised' after 2,048 starts, lead 0.0, agreement with all phases 180: 0.47, i.e. just inside rule 5(d). I suspect the false answer seen in the practice run. The rules are not changed now; seed 72 and the scrambled run follow.
- 2026-12-31 22:19 UTC VERDICT RECORDED, structure still closed: **NO CLAIM, so NOT SOLVED.**
  (a) both seeds recognised, after 2,048 and 3,072 starts, leads 0.0 and 0.5: yes. (b) the two answers agree at 0.75: yes. (c) scrambled run: not recognised after 4,096 of 16,384 starts, still running; it cannot change the verdict. (d) agreement with all phases 180: 0.47 and 0.54, the second breaks the limit of 0.5: NO.
  Prediction written now: the answer is the false "nearly all phases equal" answer and will not match the structure. Answers saved with checksums in answers/.
  Next: open PDB 5G0Z.
- 2026-12-31 22:30 UTC scrambled run finished: not recognised in 16,384 starts. Verdict unchanged. See RESULTS.md.

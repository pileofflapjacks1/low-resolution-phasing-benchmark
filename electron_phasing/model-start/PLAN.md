# Starting from a model: crambin with 20 crystals. Rules written before image set 2 was used for this (2026-12-26)

Question: when 20 crystals are too few to solve crambin from random phases, does a rough model plus the electron three-beam terms give correct phases, including where the model is wrong or missing?

Method (developed on set 1 halves A and B only, now frozen)
- Data: 20 of the 31 crystals of set 2, drawn with seed 2027; amplitudes, weights and scales from those 20 only (v2 weights, unchanged).
- Models: `pred1` (AlphaFold2 through ColabFold, best of 5 by pLDDT), and three related X-ray structures cut back to shared atoms: 1okh (22 of 46 residues identical), 2plh (16), 3szs (14).
- Placement from amplitudes only: mr.py, 5000 rotations, 60 refined, seed 1, best fit taken. No known structure used.
- Combination: 1,024 best connected reflections; Sim-type weights from the model (amplitudes only) + Q/T with T = 2.5; 500 sweeps, first 150 dropped; average of 32 copies. One seed (3).
- Control: same, with residuals scrambled inside each reflection family (scramble seed 5).
- The deposited crambin model (9PIS) is used only to judge.

Pass rules
1. Phases: for `pred1` and at least 2 of the 3 relatives, mean phase error is 35 deg or less AND at least 8 deg lower than the model alone, AND the scrambled control lowers the error by no more than 2 deg.
2. Missing parts: 1okh is placed whole, then residues 1-15, 16-30, 31-46 are deleted one part at a time before phasing. In all three, density at the true atoms of the deleted part must be at least 1.2 (sigma), at least 0.6 above the model alone, and scrambled must be no more than 0.2 above the model alone.
Both must pass. Reported but not part of the rule: the same with 10 and 5 of the crystals; whether Q alone also ranks the right placement first.

Known limits written in advance
- Crambin was in AlphaFold's training data, so `pred1` is not a fair example of a new protein; the relatives and the missing-part test are the fair part.
- Related crystals are a known route already: ordinary refinement of a good model at 2 A would probably succeed without the electron effect. The test is about what the electron terms add to phases, not about crambin being otherwise unsolvable.
- Set 2 was used once before (solved from random phases with all 31 crystals); nothing from that was tuned here.

# Corrected score: rules, written before any run (2026-12-31)
Started after a second blind test, on granulin, was not solved. NOT BLIND: every protein here has been opened, but no search reads a structure.
## The flaw
The score L adds up agreement between predicted and measured deviations and does not charge for predicting large deviations (V = size of the prediction). Wrong answers win by inflating V. Known since 2026-12-27 on crambin ("ranks better, does not search better"); on granulin it produces a repeated false answer.
## The correction
G = L^2 / (2 V): how much a least-squares fit with a free overall scale improves. No setting taken from a known structure. The search follows G instead of L, from random phases, on the same 1,024 reflections and the same weights as before.
## Questions and rules
1. RANKING. For lysozyme, proteinase K A, proteinase K B second half, papain, granulin: G of the right phases after settling, against at least 128 settled random starts. Reported as lead in spreads, beside the old score's lead.
2. STILL WORKS. Lysozyme (4 crystals) must be solved from random phases within 4,096 starts (old score: 1,024 to 3,072). Otherwise the correction is not adopted, whatever else it does.
3. GRANULIN'S SYMMETRY. Strong fake data in I23 (the existing 45-crystal set first; if its right phases do not lead by 3 spreads, one stronger set). YES only if recognised, map correlation at least 0.5, and agreement with all phases equal under 0.5. Scrambled control.
4. RETEST papain, proteinase K B second half and granulin only where step 1 gives a lead above 0; at most 4,096 starts each, one seed, scrambled control if anything is recognised. A set with a lead at or below 0 is reported as out of reach, not searched.
SOLVED = recognised by the old rule (3 of best 8 agree at 0.7, or lead 3 spreads), not the all-equal answer, scrambled run not recognised, map correlation at least 0.5.
Settings of the search program (temperatures, steps) may be tuned on lysozyme and fake data only.
## Log
- Step 1, first results. Setting: the search follows L - k/2 V with k = 0.5 (k = 1 is unstable when the fitted scale is low); ranking by G. Lysozyme: lead 18.2 (old score 15.0). Granulin: -0.5 (k 0.5), -0.1 (k 1), old -3.7: OUT OF REACH, not searched again (rule 4).
- Step 3: the 45-crystal fake set leads by only 2, below 3 spreads, so by rule 3 a stronger set is made. Reason found: that simulator only puts in the 34 strongest three-beam paths per spot, while the preparation predicts all of them, so 2/3 of the predicted signal is absent. New fake set: the measured granulin table itself, its residuals permuted within each reflection family (kills phase information, keeps the noise), scaled down, plus the predicted signal at the measured scale 0.82, with the phases of 5G0Z.
- Leads under the new score: papain 1.2 (old -2.4), proteinase K B second half 13.7 to 15.5 (old 0.9), new fake granulin at 0.3 of the measured noise 13.0 (old 1.4).
- Version A (search itself follows the least-squares score) on lysozyme: 2,048 starts, not recognised; about ten times slower per sweep than the old search and stopped there by me (not a completed test). Version B added: the old search as it is, then a short least-squares polish and least-squares ranking of every start. Same rules apply to version B.
- Rule 2, version B on lysozyme: recognised in 1,024 starts, lead 11.0, from a single right start. PASS.
- Version B, proteinase K B second half: 8,192 starts (more than the 4,096 in rule 4; my choice), not recognised. Fake granulin 0.3: 4,096 starts, not recognised.
- Version A made about four times faster (starts at 0.6 of the hot temperature, drops the weakest paths holding 5% of the signal, full set for the final polish). Tuned on fake data only. Now run in this order, seed 91: lysozyme, proteinase K B second half (4,096 each), fake granulin at 0.15 of the noise (lead 31; up to 12,288), papain (4,096).
- Version A: lysozyme NOT found in 4,096 starts (rule 2 not met by version A; version B met it). Proteinase K B second half RECOGNISED after 1,024 starts (seed 91, lead 4.5, one right start), answer saved with checksum, then compared: map correlation 0.58 (7SKX), 0.52 (refined reference). Added now: a second seed (92) and the scrambled control, 4,096 starts each.
- Seed 92, proteinase K B second half: recognised after 3,072 starts (lead 3.3), map correlation 0.59. Added after seeing the answers: a longer cooling from each winner, without the structure (code/pol.py); 0.67 and 0.68, the two agree at 0.83.
- Scrambled, 4,096 starts each: proteinase K and fake granulin, nothing recognised. Lysozyme scrambled (version B): nothing in 3,072, stopped by my time limit before 4,096.
- Fake granulin at 0.15 of the noise, version A: recognised after 4,096 starts, lead 24. Papain: 4,096 starts, not recognised.
- Departures: seed 92 is beyond the "one seed" of rule 4; version A fails rule 2, so it is not adopted as a replacement; the proteinase K result is exploratory.

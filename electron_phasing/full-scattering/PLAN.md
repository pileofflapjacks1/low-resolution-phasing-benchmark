# Does a fuller scattering calculation find a stronger signal? (written 2026-12-27 before it was built or run)
Uses the known structures (refined, moved lysozyme; refined proteinase K as the check). It is a ceiling test, not a phasing test: it asks how strong the phase signal would be if the physics were computed fully with the right phases.
Signal strength z = how many random spreads the correct phases score. Now: lysozyme 22.4 (32 sweeps). Known outcomes: 51 solved (proteinase K, and a simulation), 41 not solved (proteinase K, five crystals), 25 and 23 not solved (simulations).
NEEDED TO MATTER: z of about 45 or more on lysozyme, i.e. at least 2.0 times the present three-beam signal on the same spots.
Calculation: many-beam (Bloch wave) intensities through the whole rocking curve, for the spots with most expected information (chosen without phases), averaged over thickness and mosaic spread. Signal = intensity with the correct phases minus the average over random phase sets with the same amplitudes, so that effects that do not depend on phases do not count.
Thickness and mosaic spread are chosen on half of the reflection families; the ratio is read on the other half.
RULE: ratio >= 2.0 on the held-out half: MATTERS. 1.5 to 2.0: borderline, reported as such, no solving claim. Below 1.5: FALLS SHORT, stop here.
Control: one more random phase set in place of the correct phases must give |z| < 3. Validity checks: agrees with the three-beam formula when the scattering is weak; stable when beams are added.
## Details fixed before the main run
Validity: thin crystals, full vs three-beam formula correlation 0.90 (48 spots); 50, 80 and 120 beams agree 0.98-0.99; the old weights use thickness 200 or 7,000 A, the ends of their allowed range, for most sweeps.
Spots: the 200 with most expected information in each of the 32 sweeps (6,400). 60 beams. Thickness 200, 400, 800, 1600, 3000 A and mosaic 0.06 or 0.17 degrees; one pair for all sweeps, chosen on families with even index, read on odd. Phase-independent part: average of 4 random phase sets and their sign-reversed partners.
Because the old weights nearly ignore the "200 A" sweeps, both methods are read as sum of per-sweep z / sqrt(32) (primary) and pooled z.
## RESULT, lysozyme: FALLS SHORT
Chosen on even families: 800 A, mosaic 0.06 deg. Held-out odd families: full 13.1 vs three-beam 10.3, ratio 1.27 (primary); pooled 12.0 vs 8.6, 1.40. Scrambled -0.5/-0.1. All rows in ly_read.txt. Stop here for lysozyme; proteinase K is run once with the same settings as the planned check.
## RESULT, proteinase K (batch B, 18 sweeps, 3,600 spots, judge 7SKX)
Chosen on even: 1,600 A, 0.06 deg. Held-out: 14.8 vs 12.0, ratio 1.23 (primary); pooled 13.3 vs 12.3, 1.08. Scrambled 1.4/1.7.
## Reading
Many-beam and three-beam signals nearly coincide, so the physics is not what limits the method; what limits it is data (number of sweeps and counting noise). Estimate, not measured: lysozyme 22.4 x 1.27 = 28. As z grows with the square root of the number of sweeps, about 130 sweeps of this quality (80 with the fuller weights) would be needed for 45.
Threshold evidence: solved at 48-51; not solved at 41, 38 (crambin, halves of 20), 25, 23, 22.
Stopped here as asked.
## CORRECTION (2026-12-27, found while drafting the write-up)
The threshold evidence above was incomplete. Strengths of the true phases on 1,024 reflections, all measured data (our weights): solved at 51.1 (prot K B), 44.2 (crambin set 1, 40), 43.1 (prot K B half 1), 42.5 (crambin set 2, 31), 41.4 and 40.0 (crambin pooled halves), 36.7 (crambin set 2, 20 crystals, 1 of 128 starts). Not solved at 43.6 and 40.9 (prot K A, 7 and 5 sets, refined judge), 34.0 and 30.6 (crambin set 1 halves), 33.1 (prot K B half 2), 26.8, 15.9 (crambin 10, 5), 22.4 (lysozyme). Simulations solved at 33.6 and failed at 50.2. So no sharp threshold; overlap about 37 to 44. Lysozyme would need roughly 85 to 125 series, not 130. The lysozyme conclusion does not change: 22.4 x 1.27 to 1.40 = 28 to 31, below every solved case.

## SECOND CORRECTION (2026-12-27, after an independent agent review)
The list above mixes conditions. The proteinase K collection B halves were searched on 512 reflections only, where their strengths are 33.2 (solved, 1 start in 256) and 24.0 (failed); 43.1 and 33.1 are their 1,024-reflection values. So "all cases at 34 or below failed" is wrong. Collection A is 28.1 / 26.2 (7 / 5 sets) with deposited 7SKX and 43.6 / 40.9 with the refined reference; those two rows also use different noise settings (7 sets on the old setting: 39.0). No sharp limit; overlap roughly 33 to 44.

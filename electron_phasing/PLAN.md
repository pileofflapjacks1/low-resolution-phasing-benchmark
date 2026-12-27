# Independent check of dynamical electron phasing (crambin)
Written 2026-12-24 before any of the images were downloaded.
Claim tested: Hopkins et al., bioRxiv 10.64898/2026.12.21.775898.

Data: public raw crambin MicroED images, Zenodo 15858191 (counting mode, 12 GB) first;
15849324 (linear mode, 39 GB) only if too few crystals are usable from the first set.
Processing: DIALS, not the authors' XDS files. Phase search: own code from the published equations.

Rules
- The known structure (9PIS, or X-ray 9Z6F) is never used in processing choices, scaling, search or choice of trial.
  Given: unit cell and space group P21 (the authors gave these too).
- Crystals are split at random (fixed seed) into two halves before merging. 2.0 A cut-off.
- Each half: at least 96 random starts, keep the highest score. Same for a control in which
  residuals are shuffled among repeats of the same reflection.
PASS  : half-to-half map correlation at least 0.5 on common reflections AND at least 0.3 above
        the shuffled control, AND each half's correlation with the X-ray structure at least 0.5.
PARTIAL: the halves agree by the rule above but do not match the structure, or the reverse.
FAIL  : neither. Then run the authors' own code on the same integrated data before concluding,
        and check that simulated data with the same geometry and noise does work in our code.
If fewer than 20 crystals can be integrated, the test is inconclusive, not failed.
Simulated-data gate: our code must first phase many-beam simulated data (not three-beam simulated data,
which would be circular).
Any later change to these rules is to be listed here with its reason.

## Additions, written before any phase search on the measured data (24 Dec 2026)
- Processing: direct beam centred per frame, 2x2 binning, DIALS with the known cell as target and P2(1), static-cell scan-varying refinement, summation intensities, detector gain 55 (measured from frame differences). Reflections with partiality < 0.9 dropped.
- Crystal selection, from intensities only: keep a crystal if it indexes, median I/sigma >= 1 and its mean correlation with the other crystals >= 0.35.
- Wilson B fixed at 4 for the absolute scale (a free fit gave a negative, unphysical value, because strong low-angle spots are weakened by multiple scattering). Thickness grid extended to 7000 A because the first crystals sat at the old 2800 A ceiling. Scale fit replaced by a robust one after it ran away for two weak crystals. None of this used the known structure.
- Halves: numpy default_rng(20261224) permutation of the selected crystals in run-number order.
- Search: 1024 best-connected reflections, 96 random starts per half, linear cooling from 0.9 to 0.6 of the median local weight over 1500 sweeps, then 100 quench sweeps (chosen on simulated data). Highest score is kept. Same for the shuffled control.
- Judging: map correlation over the 1024 reflections, best of the P2(1) origins. Because the hand depends on the image orientation convention, both hands are reported; the convention is the authors' own (no flip).

## Result 1 (as pre-registered, my own software, 40 crystals, halves of 20)
FAIL. Half-to-half map correlation 0.096 (opposite hand 0.091), scrambled halves 0.048/0.064. Scores with real data (5417, 5068) are not above scrambled (5598, 5081). The known structure was not consulted.
A phase-free check of the triplet weights shows weak but real shared signal between halves: z = 4.0, against -1.2 and 0.9 for scrambled.
Next, as the rules say: compare with the authors' code on the same integrated data.

## Step 2: the authors' published code on my integrated data (written before seeing the result)
Same two halves of 20 crystals, their "--two-beam" crambin route, 2.0 A, 768 starts per arm, their defaults otherwise; variances multiplied by my measured gain of 55. Judged by their halves.py (no structure used) and then by map correlation with the deposited models, same PASS/FAIL numbers.
A pass here is "their method works on images I processed independently", not "my own software reproduces it".

## Result 2 (authors' weights code on my integrated data)
- Halves of 20 crystals, their full program, 768 starts: FAIL. Map correlation with 9PIS 0.09 and 0.07, scrambled 0.06 and 0.05. Repeated with my search on their weights (1024 reflections, 96 starts): halves 0.08 (833 common).
- Diagnostic that uses the known structure: the true phases score 38.7 and 36.9 sd above zero in the two halves (scrambled 2.1, 1.1; mirror image -22.8, -25.9). So the signal, including the hand, is in the data; but wrong phase sets score higher still with 20 crystals.
- NOT PRE-REGISTERED: all 40 crystals combined, their weights, my search, 1024 reflections, 48 starts: SOLVED. Best score 6722 (scrambled 4423), map correlation 0.847 with 9PIS (mirror 0.149); the scrambled winner 0.066. The winner was chosen by score alone. The true-phase diagnostic had been looked at before this run; no setting was changed because of it except deciding to combine the halves.
- My own weights, 40 crystals, version 1: not solved (0.188; true-phase score 6346, below the false maximum of 7840).
- My weights, version 2: adds two things the paper describes that I had left out (mosaic averaging, same-crystal error tau 0.24) and 34 beams instead of 24.

## Result 3
My weights version 2 + my search, all 40 crystals: SOLVED, 0.840 (scrambled 0.072). Subsets: about 30 crystals needed.

## Step 3: set-against-set test, written before the second image set was processed (24 Dec 2026, 05:40 UTC)
- Set 1 = the 40 crystals above (Zenodo 15858191). Set 2 = the usable crystals of Zenodo 15849324 (linear mode, different grids C1 and C3). No crystal is shared.
- Software frozen: my weights version 2 (pipe.py, half.py) and my search (joint.run, 1024 reflections, 1500 sweeps, 0.9 to 0.6), 96 starts, highest score wins, same scrambled control. Primary result = my software. The authors' weights are reported beside it.
- Same crystal selection rules (I/sigma >= 1, mean correlation >= 0.35). Variances for the linear detector are estimated from the measured background noise in each spot's own box, because counting statistics do not apply; this is the only processing change.
- PASS: set-to-set map correlation >= 0.5 on common reflections and >= 0.3 above scrambled, and set 2's correlation with the structure >= 0.5. If set 2 has fewer than 32 usable crystals, a failure is inconclusive.
- Added before looking (06:13 UTC): a structure-free cross-check. Score the phases found from set 1 (my software, chosen by score) against the triplet weights of set 2. If set 1's phases are right they must score far above zero (> 10 sd) and the mirror image and scrambled weights must not match it.
- Set 2 processing changes made from indexing and spot-position errors only: one fixed beam centre per crystal (the per-frame centre was pulled by strong spots), restrained cell, beam wobble refined, fallback indexing methods.

## Result 4 (06:30 UTC): structure-free cross-check, early
Set 1's phases on the first 17 usable set 2 crystals (97,178 shared terms): +25.6 sd; mirror image -15.0 sd; scrambled set 2 weights -0.9 sd. PASS by the rule above. To be repeated on the full set 2.
Expectation written before the full search: with this signal level set 2 alone may be too weak to solve (set 1 needed about 42 sd; set 2 is heading for about 35).

## Step 4, written 07:00 UTC before set 2 was searched
Whatever set 2 alone does, also repeat the original half-against-half test with everything: pool the kept crystals of both sets, split them at random once (numpy default_rng(20261225)), prepare each half from scratch with the frozen software, 96 starts, highest score, scrambled controls. Same numbers as the original rule: PASS if halves agree >= 0.5 and >= 0.3 above scrambled, and each half >= 0.5 with the structure. One split only, no retries with other seeds.

## Result 5: set against set. PASS
Set 2: 39 sweeps of 60 degrees, 35 processed, 31 kept. Structure-free: set 1's phases score +32.5 sd on set 2 (mirror -19.5, scrambled -1.2).
Set 2 alone, random starts, frozen software: solved (6697, median 5799, scrambled best 6286). Set 1 against set 2: 0.782 on 807 common reflections (mirror 0.123, scrambled 0.071). Against 9PIS: set 1 0.840, set 2 0.850 (scrambled 0.072, 0.142). My expectation that set 2 would be too weak was wrong.

## Result 6: Step 4, pooled halves. PASS
71 crystals, one split (35 / 36), frozen software, 96 starts each, no other seed tried. Halves agree 0.674 on 912 common reflections (mirror 0.155, scrambled 0.138). Against 9PIS 0.755 and 0.783 (scrambled 0.068, 0.055).
Caveat: scrambled best scores (6419, 6282) are higher than the real ones (6207, 6026), so the absolute score is not evidence of a solution. The gap to the median start is (real 491 and 478; scrambled 51 and 57), and so is agreement between independent halves.

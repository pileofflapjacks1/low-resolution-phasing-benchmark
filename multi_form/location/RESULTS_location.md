# Step 2 results: where the molecule sits in each crystal (2026-12-24)

**Verdict: FAIL under the rule in PLAN_location.md.** The search did not find the locations even on simulated data with the right
facing of the outline given. The measured intensities were therefore never used to search for locations.
There is no measured-data result for this step.

## What each check showed
Everything below is on simulated amplitudes unless marked otherwise.

| Check | Result |
|---|---|
| Rotations for nine forms (MEASURED data, step 1 method) | mean pair error 1.3 deg, max 3.0 |
| Scale and fall-off from the data alone, not the known structures | works, R 0.08-0.11 against the model-based version |
| Packing (no overlap) | removes 34-35% of centres in two forms and 91-94% in three; does not find the facing (truth ranked 418 of 4097) |
| Low-symmetry forms (P1, C2, P21) alone | right centres fit no better than wrong ones |
| Four high-symmetry forms, right centres, 8 A | misfit 0.207 against 0.238 for wrong ones, better than all 40 wrong sets |
| The same with one of the four wrong | 0.231, almost the same as all wrong |
| Trying every combination | about 1.6e8 triples for each of about 200 facings: unaffordable |
| Joint search, version 1 (jointrrr.py) | 0 of 12 runs from random starts |
| Joint search, version 2 (joint2.py) | 0 of 24 runs, including 4 started at the right answer that drifted away |

The outputs of the individual checks were printed, not saved, except the last one below. The scripts are in this folder.

## Last check: how many right locations are needed to start from
descent.py, descent_simulated.txt. 10 A, seven forms (the P1 anchor plus six to place), right facing given, 30 runs.
A location counts as right within 3.5 A.

| Right at the start (of 6) | Runs | All 6 right at end | At least 5 right at end |
|---|---|---|---|
| 5 | 6 | 1 | 3 |
| 4 | 9 | 2 | 3 |
| 3 or fewer | 15 | 0 | 0 (at most 3 right) |

- It depends on which ones are right: starting from 193l, 8dz7, 1aki and 2fbb, all three runs reached 5 or 6 right. The other
  two sets of four never did.
- The six runs that reached 5 or 6 right had misfits of 0.238-0.253. All 24 others ended at 0.263-0.287. So the fit still
  picks out the right answer here, in 30 runs.
- That gap is thin. The true centres rounded to the search grid score 0.263-0.270 before polishing, no better than the best
  wrong answers (from 0.263 up).

## Why it failed
The misfit only shows that locations are right once about four high-symmetry crystals are right together. Below that number there
is nothing to guide a search, and guessing four at once is unaffordable.

## Limits
- This is a failure of these searches, not proof that the intensities lack the information.
- Version 2 left even the right answer, so its settings may be poor. They were not tuned further.
- One protein, and easier than reality: simulated amplitudes, right facing given, a fairly good outline.
- The last check was added after the joint search had already failed the rule. It does not change the verdict.

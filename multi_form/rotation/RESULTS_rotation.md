# Step 1 result (2026-12-24): MARGINAL by the pre-written rule, right answer found

Mean / worst error over the 15 pairs of forms, measured intensities, no model:

| Resolution limit | radius 15 A | 20 A | 25 A |
|---|---|---|---|
| 2.5 A | **1.9 / 3.8 (picked by the rule, contrast 7.5)** | 1.6 / 2.9 | 1.2 / 2.1 |
| 3.0 A | 2.0 / 3.6 | 1.8 / 3.0 | 1.1 / 1.9 |
| 4.0 A | wrong (27 / 103) | wrong (39 / 88) | wrong (53 / 88) |

- All six 2.5 and 3.0 A settings found the right arrangement; all three 4.0 A settings failed. Contrast separates them:
  2.9-7.5 when right, 0.0-3.5 when wrong (the 3.0/15 right case at 2.9 overlaps the 4.0/15 wrong case at 3.5).
- Rule: pass needed mean <= 1.5; the picked setting gave 1.9, so marginal. 1.1-1.2 at 25 A cannot be claimed as the
  result, because it was only seen to be better with the known structures.
- Scrambled intensities, same setting: contrast 1.2, wrong by 62 deg on average.
- Simulated controls (3.0 A, 20 A): identical molecules 1.3, real models 1.3, so about 1 deg is the method's own floor.
- "Truth" is itself loose: superposing on the beta domain alone turns the forms 2.0-4.2 deg relative to 4lzt, the alpha
  domain 0.5-2.4 deg.
- Diagnostic (not part of the verdict): phasing at 3.0 A with the picked rotations, centres and 20 A outline from the
  known structures: 44 deg (exact rotations 37, random 89); at 4 A after coarse-to-fine 35.
Not addressed: molecule centres, and how the outline is turned relative to the crystals. One protein.
Code: rot.py, run.py, diag.py (diag.py needs prep_3.0.npz from ../prep.py).

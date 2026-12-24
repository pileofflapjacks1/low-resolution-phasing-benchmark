# Step 2 plan (written before any run): where the molecule sits in each crystal

Given: measured intensities, unit cells and space groups, the rotations step 1 picked (2.5 A / 15 A setting, from data only),
and one rough outline of lysozyme (20 A blur, as in the tolerance test) whose facing is NOT known. Scale and fall-off of each
data set now come from the data themselves (resolution shells matched between forms), not from the known structures.
Unknown: outline facing (3 numbers), molecule centre in five forms (14 numbers; P1 has no origin), all phases.

Method: (1) try all facings and centres, keep those where molecules do not overlap in the crystals; (2) build up the
set of forms one at a time, phasing from random starts at low resolution, keeping the arrangements with the
lowest amplitude misfit; (3) refine rotations and centres while going to 4 then 3 A.
Settings are developed on simulated amplitudes of the same crystals, then frozen; the measured data get one full run.
The packing step uses only cells, rotations and outline, so it is the same for both.
Because lysozyme is also the development case, a pass here is not a blind test; the second protein is.

Known structures are used only to score. Score: phase error of the arrangement with the lowest misfit, allowing the
choices the data cannot fix (sign, allowed origins). Random level printed alongside.
- PASS: final pick below 60 deg over all six forms at 3 A. Then go to a second protein.
- FAIL: anything else. Then stop and report. At most one repair of a clear bug is allowed on the measured data, and
  would be reported.

Amendment 1 (after simulated amplitudes and packing only; no measured amplitudes used in step 2 yet):
- On simulated data the misfit tells right from wrong centres only when about four forms are right at once, so a search over
  forms with 3 unknown coordinates each is hopeless. P1 forms have none and C2 / P21 forms have only 2.
- Three such lysozyme forms with one molecule are added: 7p6m (P1), 2pc2 (C2), 2d4j (P21). Their rotations come from the
  step 1 method on measured intensities (2.5 A / 15 A setting, unchanged). Polar forms are placed first, the rest after.
- Pass rule unchanged, scored over all forms used.

Amendment 2 (after simulated amplitudes only): trying every combination of centres is unaffordable (three 3-coordinate forms must be right
together before the misfit shows it: about 1e8 combinations for each of ~200 facings). Last method to be tried: a joint projection search
in which every step re-chooses each form's centre from all clash-free candidates while the phases are being
solved. It must first work on simulated data with the RIGHT facing given; only then is the facing searched and the
measured data used. If it does not work there, step 2 fails without using the measured data.

Outcome (2026-12-24): FAIL under Amendment 2. The joint search did not work on simulated data with the right facing, so the
measured data were never used for locations. After it failed, one more simulated check (descent.py) measured how many right
locations a simple one-crystal-at-a-time search needs to start from. It was not a further attempt at the pass rule.

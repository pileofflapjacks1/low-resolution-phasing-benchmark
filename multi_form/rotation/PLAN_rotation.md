# Step 1 plan: rotations between crystal forms from measured intensities only (written before any run)

Forms: 193l, 8dz7, 1aki, 2fbb, 1ps5, 4lzt (lysozyme, one molecule per asymmetric unit).
Method: Patterson maps from normalised measured intensities (E^2 - 1, no phases, no model), compared inside a sphere by a
cross-rotation function for all 15 pairs. The five rotations relative to 4lzt (P1, one orientation) are then
chosen jointly so that all 15 pairs agree, and refined on the same score.
Settings, tried in full and all reported: resolution limit 2.5, 3.0, 4.0 A (low limit 10 A); outer radius 15, 20, 25 A
(inner 4 A). The reported answer is the setting whose best joint solution stands out most from its next distinct
rival (score gap over the spread of rivals), chosen without the known structures.
Known structures: used only to score, and for a separate simulated control.

Score: rotation error of each of the 15 pairs against the superposed structures, allowing crystal symmetry.
The tolerance test worked with 1 deg per form, which is about 1.5 deg between two forms; 2 deg per form (3 deg) failed.
- PASS: mean pair error <= 1.5 deg and every form on the right peak (< 10 deg).
- MARGINAL: every form on the right peak, mean pair error 1.5 to 3 deg.
- FAIL (end the approach): any form on a wrong peak, or mean pair error above 3 deg.
How well "truth" is defined is also reported (superposing on each lysozyme domain separately).

Added after the nine runs: (1) scrambled-intensity control at the setting the rule picked (2.5 A, 15 A);
(2) a diagnostic, not part of the verdict: phase with the rotations found at that setting while taking the molecule
centres and 20 A outline from the known structures, to see if this rotation accuracy is enough on its own.

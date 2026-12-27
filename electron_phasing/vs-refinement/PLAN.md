# Electron terms against standard refinement. Rules written before the set 2 comparison was run (2026-12-26)

Data: the 20 and 10 crystals of set 2 used in ../model-start (T20, T10), same amplitudes for every arm.
Standard route: Servalcat 0.4.142 maximum-likelihood refinement, electron scattering factors, jelly-body restraints, 40 cycles, 5% free set, same starting placement. For missing parts also six rounds of adding free atoms at difference-map peaks (build.py). Of its three outputs (model map, 2mFo-DFc map, best round with added atoms) the lowest phase error is taken using the known structure, which favours the standard route.
Electron route (main arm): the refined model as prior plus the three-beam terms, T = 2.5, frozen as before. Control: scrambled terms. Also reported: placed, unrefined model + electron terms.
Judged on the same 1,024 reflections against 9PIS.

Pass rules (20 crystals)
1. Missing parts (1okh, residues 1-15, 16-30, 31-46 deleted): refined+electron has phase error at least 5 deg lower and density at the deleted atoms at least 0.3 higher than the best standard result, in all three.
2. Complete models (pred1, 1okh, 2plh, 3szs): refined+electron has phase error at least 3 deg lower than the best standard result in at least 3 of 4.
Scrambled terms must not beat the refined model in any case.
10 crystals: reported, not part of the rules.

Seen on set 1 before writing this: complete models 28.4 -> 23.3 and 27.4 -> 23.1 (rule 2 size); missing parts 40.0 -> 28.8 and 44.0 -> 37.8; density .87 -> 1.39 and .84 -> 1.18; free atoms did not help.
Set 2 with the electron terms and unrefined models was already seen in the earlier test; the refined arms were not.

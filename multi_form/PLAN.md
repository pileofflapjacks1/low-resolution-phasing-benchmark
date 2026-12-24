# Lysozyme multi-crystal-form phasing test: plan (written before any run on measured data)

Question: can phases be recovered from random starts by combining measured amplitudes from several crystal
forms of one protein, when the molecular outline and the position of the molecule in each cell are given?

- Forms (all one molecule per asymmetric unit, so no internal symmetry helps): 193l P43212, 8dz7 P212121,
  1aki P212121 (different cell), 2fbb P6122, 1ps5 C2, 4lzt P1. Resolution limit 3.0 A.
- Taken from the known structures (deliberately easy): outline (10 A blur of 193l, volume 22,100 A^3),
  molecule positions, and the scale / B factor of each measured data set.
- Unknown: all phases, and the density inside the outline. No atoms, no positivity, no histogram.
- Search: relaxed-reflect-reflect between "amplitudes equal the data" and "one common density inside the
  outline, flat solvent outside, explains all forms". Settings tuned on simulated data only, then frozen.
- Data sets: S1 simulated, identical molecule in all forms; S2 = S1 + 10% amplitude noise;
  S3 simulated from each form's own model (molecules differ as they really do); M measured.
- Solved: F-weighted mean phase error < 60 deg over all forms against model phases (random = 90;
  Yoshimura 2016 built a model at 57). The answer reported is the run with the lowest amplitude misfit,
  picked without looking at phases.
- Controls: one form alone (193l) for S2 and M.
- 32 random starts per data set.
- STOP RULE: if S2 is solved and M is not solved in any start, the idea is closed.
  If S2 is not solved, the test itself is invalid and says nothing about the idea.

Amendment 1 (after S1 only, before S2, S3 or M): amplitudes cannot tell a density from its negative, and the
planned "mean density positive" choice of sign failed in S1 (errors near 173 deg). The sign is now chosen by
positive skewness of the density. Frozen settings: beta 0.5, 400 search + 60 polishing steps, 32 starts.

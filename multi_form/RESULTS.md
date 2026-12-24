# Result (2026-12-23): passed the stop rule at 3.0 A

Phase error = F-weighted mean against phases of each form's deposited model; 90 = random.
"Best" = lowest amplitude misfit, chosen without phases.

| Data | Starts | Best run | Runs under 60 deg |
|---|---|---|---|
| S1 simulated, identical molecules (1000 steps, 8 starts, old sign rule) | 8 | 6 | 5 |
| S2 simulated + 10% noise | 16 | 8 | 14 |
| S3 simulated, molecules differ as in the real crystals | 16 | 30 | 4 |
| M measured, seed 3 | 32 | 31 | 11 |
| M measured, seed 11 | 32 | 32 | 20 |
| M scrambled within resolution shells | 32 | 92 | 0 |
| M one form alone (193l) | 32 | 89 | 0 |
| S2 one form alone (193l) | 32 | 92 | 0 |

- By resolution, best measured run (seed 11): 21 deg beyond 6 A, 20 at 6-4 A, 26 at 4-3.5 A, 53 at 3.5-3.0 A.
- Separate map check (mapcheck.py): correlation with the model-phased map 0.84 (random phases 0.00);
  mean density at backbone atoms 1.71 sigma (model phases 2.00, random 0.06).
- Deviations from the plan: S1/S2/S3 used 8/16/16 starts, not 32; sign rule changed after S1 (PLAN.md).
- Weak point: sign. A density and its negative fit equally well; the skewness rule picks the wrong sign in some
  runs (errors near 140), including one whose misfit (0.189) nearly tied the best (0.187).
- Given from the known structures: outline, molecule positions, per-form scale and B. Not phasing without a model.
- One protein, all forms of hen lysozyme, no model building attempted.

Run: see README.md in this folder.

Correction, 24 December 2026: the seed 11 row first said 21 runs under 60 deg. The saved output has 20. The sign problem is also
worse than "some runs" suggests; see REPORT.md.

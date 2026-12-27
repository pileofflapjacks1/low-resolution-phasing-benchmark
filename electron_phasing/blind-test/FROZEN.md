# Frozen settings, 2026-12-26 (before any new protein was chosen)
- Processing: detector held in the angle-dependent refinement; triclinic cell to absorb distortion; integration box from spot size.
- Units per electron: 2.5 x slope of background variance against background mean, measured per camera.
- Weights: pipe4.prepare, tau 0.24, 34 paths, 1,400 strongest families, Wilson B fixed at 10 for proteinase K (new protein: B from its own Wilson plot), resolution 3.0 A or the data limit if worse.
- Selection: sweeps with median amplitude agreement >= 0.35 with the others.
- Mirroring: decided per camera format, by which setting gives agreement between groups and a stand-out score, never from a known structure.
- Search: 512 best-linked reflections (1,024 as a second run), temperature 1.5 to 0.5 of the median local weight, 1,500 sweeps, 256 starts, seed 2. Answer = top score.
- Claim solved only if top score stands out from the median by more than in the scrambled control. The known structure is opened after that is written down.

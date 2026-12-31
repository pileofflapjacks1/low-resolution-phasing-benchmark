# Papain, first half (Zenodo 14876608, mixtures archive, 23.2 GB). Written before the download, 2026-12-29
Open test: the known structure (9NAE, or the closest published papain model) measures the strength; it is not blind.
Data: 12 tilt series, P212121, about 42 49 100 A, crystals soaked with different ligand mixtures.
Processing as in lysozyme-apollo (same detector, distance, axis; zero counts trusted), choices from indexing, spot residuals and symmetry agreement only.
1. Usable: single main lattice, right cell, median amplitude agreement with the others >= 0.35 (3 A tables). If the crystals fall into groups, the largest group agreeing within 0.10 of its own level is the primary pool.
2. Fit: median misfit R per crystal reported (lysozyme here 0.28).
3. Strength: true phases on 1,024 reflections, 3.0 A, frozen weights (tau 0.24, 34 paths, 1,400 families), reference placed as a rigid body, protein atoms only. Controls: scrambled within 3 of zero; mirror setting = images as stored, as found for this detector, other setting also reported.
   The simulation that matched lysozyme gives 40.8 for 12 papain crystals.
   >= 36 (0.9 of that): RECOMMEND the second half. < 36: STOP, second half not worth fetching.
   (33, the lysozyme limit, does not carry over: papain has 1.8x as many phases.)
4. No phase search on the first half unless strength is >= 57, the level 24 crystals would reach.
Second processing attempts after strength is seen are counted and reported.

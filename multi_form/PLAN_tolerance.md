# Tolerance test: plan (written before any run)

Measured amplitudes, six lysozyme forms, 3.0 A, search settings frozen from the first test (beta 0.5, 16 starts,
300 search + 60 polishing steps). Errors are added to every form independently: a rotation of the stated angle about a
random axis and a shift of the stated length in a random direction.

What counts as realistic without the structure (my judgement, not taken from a paper):
- positions: 5 deg and 2 A per form, about what I would expect from matching low-resolution shapes or
  rotation functions between forms. 2 deg and 1 A would be a very good case; 10 deg and 4 A a poor one.
- outline: "fair" = 15 A blur at the right volume; "realistic" = 20 A blur with 20% too much volume (like a shape from
  solution scattering). "Ellipsoid" = only the three principal dimensions known.

Score: phase error (F-weighted, against deposited-model phases) of the run with the lowest amplitude misfit.
Two things the data cannot fix are factored out: overall sign, and origin shifts along free directions (P1, C2).
Those allowances lower the score of a random answer below 90; the random level is printed for each run.
Solved = below 60 deg.

Position correction: from the best run (by misfit), refine each form's 6 rigid-body numbers against the amplitudes,
rebuild, search again; up to 3 rounds. Uses no phases or models.

Decision, on the combined case (realistic outline AND 5 deg / 2 A), 3 random draws of the errors, correction allowed:
- solved in 0 of 3: END this line of work.
- solved in 2 or 3 of 3: worth a second protein.
- 1 of 3: marginal; report, no automatic continuation.
Still given from the known structures: per-form scale and B factor, and the outline is derived from the true molecule.

Amendment 1 (after: exact outline with 0.5/0.25, 1/0.5 and 2 deg/1 A, and fair outline alone; before any run of the
decision case): small position errors break the 3 A search, outline errors do not. The planned decision case is run as
written. In addition, and reported separately because it was added afterwards, a coarse-to-fine version: search and
correct positions at 10, 8, 6, 5, 4 then 3 A, still choosing runs by misfit only. The line is ended only if both fail.

Amendment 2 (after coarse-to-fine: 2 deg/1 A recovered to 48 deg at 5 A; draw 1 of the decision case got stuck at
10 A with 87 deg at 5 A): one last version adds a random search over the positions themselves at 10 and 8 A
(basin hopping from the wrong starting positions, accepted on misfit only) before going finer. Same three draws, same
60 deg pass mark, same 0/3, 1/3, 2-3/3 rule. No further variants after this one, whatever it shows.

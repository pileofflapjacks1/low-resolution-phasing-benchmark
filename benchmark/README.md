# Low-resolution phasing benchmark (pilot)

A test set for methods that solve small-molecule crystal structures from
intensities when the data stop short of atomic resolution. Every entry is a
published structure with **measured** intensities from the Crystallography Open
Database, cut at 2.5, 2.0, 1.7, 1.5 and 1.2 Å, plus the full data (0.84 Å) as a
reference.

Three things set it apart from the test sets used so far:

1. **Real data.** Measured intensities with their errors, not intensities
   calculated from the answer.
2. **An information budget for every case.** Each entry and cut carries
   `rho`, the number of unique reflections per unknown coordinate, and the
   margin-curve prediction of how well the best wrong structure can fit
   (`budget`). Below `rho` of about 1.6 the data are predicted not to single out
   one structure, so a method that still returns the right answer there is
   drawing on prior knowledge rather than on the measurement.
3. **A no-data control.** The same entries with the intensities shuffled within
   resolution shells. Report the success rate on the control next to the
   success rate on the real data. The difference is what the data contributed.

This is a pilot. See "Limits" before relying on it.

## Contents

`pilot/` holds 468 structures containing only C, H, N and O, with no disorder
and no atoms on special positions, each measured to at least 0.84 Å with 90 %
completeness, and each with a published model that reproduces the data
(R below 0.15 in our reader).

| Space group | Entries | Atoms to find, median (range) |
|---|---|---|
| P-1 | 110 | 26 (13 to 70) |
| P2₁2₁2₁ | 110 | 23 (10 to 36) |
| P2₁/c (settings c, n, a) | 110 | 13 (8 to 33) |
| P2₁ | 97 | 27 (14 to 68) |
| C2/c | 41 | 15 (8 to 20) |

| Cut | Median reflections | Median rho, symmetry used | Median rho, symmetry ignored | Entries with rho below 1.6 |
|---|---|---|---|---|
| 2.5 Å | 72 | 1.25 | 0.72 | 435 |
| 2.0 Å | 140 | 2.52 | 1.42 | 21 |
| 1.7 Å | 224 | 4.17 | 2.35 | 0 |
| 1.5 Å | 324 | 6.15 | 3.47 | 0 |
| 1.2 Å | 628 | 12.07 | 6.83 | 0 |
| 0.84 Å | 1776 | 35.28 | 20.02 | 0 |

Files:

- `pilot/entries/ID/meta.json`: cell, space group, non-hydrogen cell contents,
  number of coordinates to find, and for each cut the number of reflections,
  completeness, `rho`, `rho_without_symmetry` and `budget`.
- `pilot/entries/ID/d<cut>.hkl`: what a method may use. One line per unique
  measured reflection: `h k l F² sigma`. Symmetry copies and Friedel pairs are
  merged and systematic absences removed. `d0.8.hkl` is the full data.
- `pilot/truth/ID.xyz`: published non-hydrogen atoms of the asymmetric unit.
  For scoring only.
- `pilot/cod_ids.txt`: the database identifiers, so the set can be rebuilt from
  source with `build.py`.

## Rules

A method may use, for one entry and one cut: the cell, the space group, the
non-hydrogen cell contents and the `d<cut>.hkl` file. It returns atom positions.

`score.py` compares them with the published structure at any origin and in
either hand. An atom is found when a submitted atom lies within 0.5 Å of it. A
structure is **solved** when at least 80 % of the atoms are found and no more
than 10 % extra atoms were submitted. Random positions typically score 15 to
35 % under this rule because the best shift is searched for, which is why the
bar is set at 80 %.

Because the answers are public, the benchmark relies on honest use. Learned
methods should state whether any of these database entries were in their
training data.

## Scripts

| Script | What it does |
|---|---|
| `build.py` | Builds entries from database files (needs `gemmi`, `numpy`) |
| `score.py` | Scores one submission |
| `no_data_control.py` | Writes the shuffled control set |
| `baseline_charge_flipping.py` | Baseline: charge flipping, then peak picking |
| `run_baseline.sh` | Runs the baseline on every entry |
| `summarise.py` | Tables of contents and of results |
| `symmetry_margin.py`, `symmetry_margin_analyse.py` | Test of the information budget with symmetry imposed |
| `molecule_search.py`, `molecule_search_analyse.py` | Solving with the molecule known (rigid body plus bond twists) |
| `molecule_search_strong.py` | The same with more starts or replica exchange |
| `ellg_compare.py` | Compares reflections per unknown with the expected log-likelihood gain of Oeffner et al. (2018) |
| `ideal_geometry.py` | Builds molecules from their diagrams (needs `rdkit`); used by `molecule_search.py --ideal` |

## Baseline results

Charge flipping followed by peak picking, three starts per case
(`results/charge_flipping.txt`, tables in `results/summary.txt`):

| Cut | Solved on real data (468 entries) | Solved on the no-data control (117 entries) |
|---|---|---|
| 0.84 Å | 372 (79 %) | 0 |
| 1.2 Å | 29 (6 %) | 0 |
| 1.5 Å | 0 | 0 |
| 1.7 Å | 0 | 0 |
| 2.0 Å | 0 | 0 |
| 2.5 Å | 0 | 0 |

So the pipeline works where it should, and everything below 1.2 Å is open. At
2.0 Å all but 21 entries have `rho` of 1.6 or more, which the budget reads as
"determined by the data in principle", and the baseline solves none of them.
That gap is what the benchmark is for.

## Limits

- **The budget has had one test with symmetry imposed; the changeover came lower than predicted.** The
  margin curve was first measured on structures treated without symmetry. Here
  `rho` counts unique reflections against the coordinates of the asymmetric
  unit. `symmetry_margin.py` checked this on 60 entries (12 per space group) at
  2.5, 2.0 and 1.7 A by searching, with the symmetry imposed, for wrong
  structures that fit the data (`results/symmetry_margin_summary.txt`):

  | rho | Cases | A wrong structure fits at least as well as the published one | Published structure R, median | Best wrong R found, median | Law |
  |---|---|---|---|---|---|
  | below 1.2 | 21 | 15 (71 %) | 0.030 | 0.022 | 0.015 |
  | 1.2 to 1.6 | 42 | 6 (14 %) | 0.044 | 0.061 | 0.043 |
  | 1.6 to 2.1 | 15 | 0 | 0.058 | 0.137 | 0.084 |
  | 2.1 to 3.0 | 46 | 0 | 0.077 | 0.212 | 0.144 |
  | 3.0 to 4.0 | 22 | 0 | 0.089 | 0.253 | 0.186 |
  | above 4.0 | 34 | 0 | 0.111 | 0.348 | 0.248 |

  The changeover sits at rho 1.2 to 1.6, below the 1.6 to 2.1 the curve
  predicted: all 21 wins by a wrong structure are at 2.5 A. The search was
  light (three starts per case; it reached the true structure in 3 of 180
  cases), so these counts are lower bounds on how often a wrong structure can
  win, and the test cannot show that a structure is unique.

  **Correction.** An earlier version of this table (21/21, 30/42, 7/15, 2/46,
  0/56) was wrong. Amplitudes were not corrected for their fall-off with
  resolution when a case had fewer than 160 reflections, which inflated the R
  of the published structure. The error was found in an agent review on
  22 December 2026. The old outputs are in `results/before_scaling_fix/`.
- **Only one baseline, and a weak one.** Charge flipping is a floor. SHELXT and
  SIR, the programs any new method should be compared with, need licences and
  were not run. Results from them are welcome.
- **Narrow chemistry.** C, H, N, O organics from one journal, five space
  groups, no disorder. No heavy atoms, no solvent-rich or large structures.
- **Scoring ignores element types and hydrogen atoms.**
- **The control keeps the cell and contents.** A method that can guess a
  structure from those alone will score on the control, which is the point, but
  the control cannot tell memorising this structure from general chemical
  knowledge.

## Solving with the molecule known

`molecule_search.py` treats each bonded fragment as a body with fixed bond
lengths, angles and rings, and searches only for its position, orientation and
the twists about rotatable bonds, with the space-group copies generated. This
is the direct-space method long used for powder data (DASH, FOX and others);
the method is not new. On 60 entries (12 per space group, four random starts
each, the start with the lowest R taken as the answer):

| Cut | Solved, molecule known | Solved, free atoms (charge flipping or annealing) |
|---|---|---|
| 2.0 A | 35 of 60 (58 %) | 0 |
| 2.5 A | 34 of 60 (57 %) | 0 |
| 3.0 A | 29 of 60 (48 %) | not run |
| 4.0 A | 5 of 58 (9 %) | not run |

The unknowns drop from a median of 48 coordinates to 9. In 103 of the 104
cases where some start reached the true structure, it was also the start with
the lowest R, so the answer could be picked without knowing it. (Figures after
the scaling correction described under Limits; before it: 29, 35, 27, 2.)

The information budget with the unknowns counted as rigid-body and twist
parameters:

| Reflections per unknown | Cases where a wrong structure was found | A wrong structure fits at least as well as the true one |
|---|---|---|
| below 1.2 | 16 | 16 |
| 1.2 to 1.6 | 20 | 15 |
| 1.6 to 2.1 | 15 | 3 |
| above 2.1 | 162 | 0 |

The changeover lies between 1.6 and 2.1, higher than for free atoms with
symmetry. It is probed almost only at 4.0 A (32 of the 34 ambiguous cases), so
rho and resolution cannot be separated here. The best wrong structure found
fits 12 to 19 % worse than the margin curve allows
(`results/molecule_search_summary.txt`). Failures above the changeover are
failures of the search, and they grow with the number of unknowns: at 2.0 and
2.5 A, 96 % solved with 5 to 7 unknowns, 72 % with 8 to 10, 9 % with 11 to 14.

### With the molecule built from its diagram

The caveat that the molecular shape came from the published structure has been
tested. `ideal_geometry.py` reads only the bonding, bond orders and
stereochemistry from the published structure (what a chemist's drawing holds)
and builds fresh three-dimensional models with RDKit (ETKDG, then MMFF94). A
single built model often has the wrong ring pucker, so up to eight distinct
shapes are kept per molecule and the starts cycle through them. 49 of the 60
structures could be built this way; the other 11 are salts or have a molecule
on a symmetry element. On those 49, with eight starts and the lowest R taken
as the answer (`results/molecule_search_ideal_raw.txt`):

| Cut | Solved, built shapes, 8 starts | Solved, published shape, 4 starts |
|---|---|---|
| 2.0 A | 34 of 49 (69 %) | 33 of 49 |
| 2.5 A | 29 of 49 (59 %) | 31 of 49 |
| 3.0 A | 33 of 49 (67 %) | 27 of 49 |

So the result does not depend on borrowing the shape from the answer. The fit
of a solved structure is slightly worse with built shapes (R higher by 0.01 in
the median), and in none of the 141 cases did a wrong structure fit as well as
the published one. The comparison is not at equal effort: eight starts against
four. Not run at 4.0 A. (Figures after the scaling correction; before it:
32, 33, 33.)

More effort helps, and a cleverer search did not: the 25 entries unsolved at
2.5 A were re-run with `molecule_search_strong.py` at three times the effort.
Twelve more plain starts solved 13 of them; replica exchange with the same
number of moves solved 11. Counting the plain starts, 48 of 60 (80 %) are
solved at 2.5 A with 16 starts, and in no case did a wrong structure fit as
well as the true one. That re-run was made before the scaling correction and
has not been repeated (`results/before_scaling_fix/molecule_search_strong_raw.txt`).

Prior work. A second literature check found the closest antecedent in protein
crystallography: Oeffner et al., Acta Cryst. D74, 245 (2018), give an empirical
rule for molecular replacement that a log-likelihood gain of about ten times
the number of degrees of freedom is enough for a confident placement (about 60
for six, 50 in polar groups, 30 in P1), with the expected gain computable in
advance from the number of reflections and the model's completeness and error.
That is already a threshold in information per unknown for a known rigid
model, and it handles model error, which the rule here does not. In powder
work, Kabova et al., J. Appl. Cryst. 50, 1411 (2017), report that success falls
steeply with degrees of freedom and name resolution and reflection count as
fundamental, without a ratio; Shankland, J. Res. NIST 109, 143 (2004), gives
"at least 2.5 A" for one molecule. What remains distinct here: a count in plain
reflections per unknown that needs no model, a changeover also for free
atoms with symmetry, and a simulated curve for the fit of the best wrong
structure. Whether that adds to the 2018 rule for a known molecule is for
someone who knows that work to judge. Both papers were first read as summaries (the 2018 paper has since been read in full), and
the search was not a systematic review.

Symmetry test re-run after the second review (`symmetry_margin_checked.py`,
`results/symmetry_margin_checked_summary.txt`): the 60 entries at 2.5 Å with 10
starts in place of 3, and the shell from 2.5 to 2.0 Å held back and never fitted.

| Group | Cases | Wrong structure fits as well as the truth | ...and also on held-back data |
|---|---|---|---|
| No centre, rho below 1.2 | 19 | 14 | 0 |
| No centre, rho 1.2 to 1.6 | 5 | 3 | 0 |
| Centre, rho below 1.2 | 2 | 2 | 0 |
| Centre, rho 1.2 to 1.6 | 34 | 6 | 0 |
| All | 60 | 25 | 0 |

More starts raise the count from 21 to 25. On the held-back shell the refined
published structure has a median R of 0.18; none of the 600 wrong end points
is below 0.38 (median of the best-fitting ones 0.69). As in the molecule test,
the ties on the fitted data are over-fitting, and the held-back shell is extra
data, so this does not show that 2.5 Å data alone would suffice. No start
reached the true structure.

Cross-validation inside the cut (`symmetry_margin_crossval.py`,
`results/symmetry_margin_crossval_summary.txt`): the reflections to 2.5 Å are
split at random into five parts; each part in turn is held back while the
search (3 starts) and the refinement of the published structure use the other
four. Nothing beyond 2.5 Å is used.

| | Published structure, refined | Best-fitting wrong structure |
|---|---|---|
| Fits the four fitted parts at least as well as the other | | 237 of 300 runs |
| Held-back R, averaged over the five parts, median | 0.13 | 0.69 |
| Range over the 60 structures | 0.06 to 0.29 | 0.48 to 0.80 |

The two ranges do not overlap, and a single wrong end point did as well as the
published structure on the held-back part in 1 of 900. So at 2.5 Å, where the
fit alone cannot pick the structure, cross-validation on the same data did in
all 60. Cautions: the wrong structures are end points of a search that
minimised the fit, not structures built to pass cross-validation; the
published structure was refined from its known positions because no search
here reaches it; the idea is not new: Brünger (1993, Acta Cryst. D49, 24-36, read in
full) showed for one protein at 1.8 Å that incorrect arrangements of equal
atoms fit as well as the correct one but have higher free R, and proposed free
R as a score for ab initio searches, and SHELXD ranks trial solutions on
reflections left out of the phasing. What is added here is the measurement.

The same five-part test on the molecule-known search at 3.0 Å
(`molecule_search_crossval.py`, `results/molecule_search_crossval_summary.txt`),
where the search does reach the true structure: 900 search results, 131 right
(at least 80 % of atoms within 0.5 Å), 728 wrong (under 50 %) and 41 in between,
counted as neither, about 7 reflections held back per run.

| Rule | Right results passing | Wrong results passing |
|---|---|---|
| Fitted R below 0.10 | 102 of 131 | 40 of 728 |
| Fitted R below 0.15 | 129 of 131 | 130 of 728 |
| Held-back R below 0.25 | 115 of 131 | 21 of 728 |
| Held-back R below 0.30 | 122 of 131 | 38 of 728 |

Here there are about three reflections per unknown and the fit already tells
right from wrong well (area under the curve 0.953); the held-back R is a little
better (0.963), a difference this test cannot tell from noise. Within a run, the lowest
fitted R picked a right result in 85 of 88 runs that had one, the lowest
held-back R in 86. So cross-validation helps most where over-fitting is
strongest, near one reflection per unknown, and little where the fit is
already decisive.

Re-run after the second review (`molecule_search_checked.py`,
`results/molecule_search_checked_summary.txt`): all 60 entries at 4.0 Å with 10
starts (and two low-data cases at 3.0 Å), with moves that make molecules
overlap (atoms of different molecules under 2.2 Å) rejected, and the shell just
beyond the cut (0.8 x cut to cut) held back and never fitted.

| rho (molecule) | Cases | Wrong structure fits as well as the truth | ...and also on held-back data |
|---|---|---|---|
| below 1.2 | 16 | 16 | 0 |
| 1.2 to 1.6 | 20 | 9 | 0 |
| 1.6 to 2.1 | 15 | 0 | 0 |
| above 2.1 | 9 | 0 | 0 |

With overlaps excluded the ambiguous cases fall from 34 to 25 and none is left
above rho 1.6. On the held-back shell the refined published structure has a
median R of about 0.11 and the best wrong structures 0.5 to 0.7, so the ties on
the fitted data are over-fitting of about a dozen reflections. The held-back
shell is extra data, so this does not show that 4 Å data alone would suffice.
Solved at 4.0 Å with 10 starts: 13 of 58. Hydrogens are still not modelled.

Comparison with that rule (`ellg_compare.py`, `results/ellg_compare.txt`). The
expected log-likelihood gain was computed for the 238 cases above under stated
assumptions (complete, accurate model: 97 % of the scattering, 0.2 A error, no
solvent term; centric reflections handled by our own extension). Under those
assumptions every reflection carries nearly the same gain, about 0.8 nats, so
the gain per degree of freedom is about 0.8 times rho by construction, and the
agreement is arithmetic, not an independent finding: the logarithms correlate
at 0.996, and both give an area under the curve of 0.992 for telling ambiguous
from unambiguous cases (213 cases where a wrong structure was found) and 0.77
against 0.76 for predicting a solution. For a known molecule the
reflections-per-unknown count is therefore the 2018 score in other units, not a
new principle. A real comparison needs models with realistic error and missing
parts, which was not done. An earlier remark here, that ambiguity ended far
below the 10 per degree of freedom of the 2018 paper, compared two different
things and is withdrawn.

Caveats: in the main tables the fragment geometry, including ring shapes, was
taken from the published structure; the section above removes that shortcut
for 49 structures. Bonding and stereochemistry are still read from the answer.
Hydrogen atoms and thermal motion are left out. Four starts is a light search.

## What did not work as a solver

Third agent review (23 December 2026) of the held-back runs: no leak of
held-back reflections into the fitting was found, and shuffling the measured
amplitudes removed the published structure's advantage, as it should. Known
faults, not yet fixed:
- FIXED: `experiments/cv_steered_search.py` used to re-anneal the kept
  candidates at a temperature that destroyed even the published structure. Kept
  candidates are now refined at zero temperature only, both modes share a seed,
  and the reported score comes from a fifth used neither for fitting nor for
  ranking. Re-run (`experiments/results_cv_steered_search.txt`): none of the 9
  smallest structures solved in either mode; best member ever seen 42 % of
  atoms right. With the published structure seeded into the population
  (`--seed-truth`, `experiments/results_cv_steered_search_truth_seeded.txt`),
  ranking by held-back R kept it on top through every generation in 3 of 3
  entries and ranking by fitted R dropped it after one. The held-back mode ends
  with WRONG structures (15 to 31 % of atoms right) whose R on the reporting
  fifth is 0.09 to 0.33, as low as the published structure's: selecting on
  held-back data over many rounds over-fits it.
- FIXED: `molecule_search_checked.py` used to count the bond between the two
  halves of a molecule on a symmetry element as an overlap (6 of 60 entries).
  Those pairs are now exempt and the six entries were re-run for both
  molecule runs; counts moved by at most three (the tables above for the 3.0 Å
  cross-validation show the figures before the fix; current figures are in
  `results/molecule_search_crossval_summary.txt`: 131 right, 728 wrong, 41 in
  between; fitted R below 0.10 passes 102 and 40; held-back R below 0.25 passes
  115 and 21; lowest fitted R right in 85 of 88 runs, lowest held-back R in 86).
  Earlier outputs are in `results/before_overlap_fix/`.
- The published structure's held-back R is flattering: after the search's own
  cold annealing schedule it rose from about 0.1 to 0.3-0.4 in three entries.
- Wrong structures that fit ALL the data were never themselves cross-validated;
  the wrong results in the cross-validation runs are fresh searches on each
  four fifths.
- The first of the two checked runs covers 58 usable cases at 4.0 Å (10
  starts) and two at 3.0 Å (6 starts); "13 of 58 solved" compares with 6, not
  5, under the same definition (any start right).

The first steered-search run and its conclusion ("gives no slope") are
superseded by the repaired run described in the review note above. The
partly-right check stands (`experiments/results_cv_gradient.txt`, 20
structures): held-back R is 0.13 for the published structure, 0.47 when 85 % of
its atoms are kept and the rest randomised, and 0.60 to 0.68 from 70 % down to
none.

`experiments/` holds three attempts to solve entries by moving independent
atoms with the symmetry imposed: ten times longer annealing, replica exchange,
and coarse-to-fine fitting. On a nine-atom P2₁/c structure (COD 2212621) none
found the true structure at 2.0, 1.7 or 1.5 Å, although its fit is clearly the
best there at 1.7 Å (R 0.20 against 0.275 for the best structure found). At
2.0 Å the best wrong structure found came close to it (0.144 against 0.121).
These figures predate the scaling fix. The data appear to favour the answer, but a random walk over atom
positions does not reach it. Raw output is in `experiments/results_2212621.txt`.

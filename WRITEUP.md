# Do the data pick the structure at low resolution? A cross-validation test, a margin curve and a benchmark

Dec 23, 2026 · Joe

> **Work in progress: this report needs further review.** No crystallographer has checked it, and it has not been peer reviewed. So far only AI agents have reviewed it. The results are preliminary and may change, so please do not rely on them without checking them yourself. Corrections and criticism are welcome.

## Summary

This version is of 23 December 2026; the first was of 21 December. How this was made: the computations, literature checks and drafting were done by Claude, an AI model, at the author’s direction. All review so far was by AI agents, in three rounds. No crystallographer has checked it. X-ray diffraction records the intensity of each reflection from a crystal but loses its phase. For small molecules at high resolution the atomic structure can still be recovered from intensities alone. As resolution drops this stops working. This study asks a simple question about that boundary: **how many measured reflections per unknown atomic coordinate does it take before the data single out the right structure?**

The approach is to measure, for a given amount of data, how well the best *wrong* structure can fit. That misfit is the safety margin protecting the right answer. If the margin is smaller than the experimental and model error, the data cannot tell right from wrong.

**Where this stands on 23 December 2026.** After two rounds of review and four further runs, the main result is different from the one this study set out with.

- **At low data the fit cannot pick the structure, but a held-back score recognises it.** Near one reflection per unknown, wrong structures fit the data as well as the true one. They are over-fits: on reflections held back from the fitting they do far worse. On 60 measured structures at 2.5 Å, with the data split in five parts and nothing beyond 2.5 Å used, a wrong structure fitted the used part as well as the true one in 237 of 300 runs, and did as well on the held-back part in 1 of 900. The true structure scored 0.06 to 0.29 on held-back data and the best wrong ones 0.48 to 0.80, with no overlap. Three limits on what this shows. The true structure was refined from its published positions, so the test shows the data would recognise the answer if handed it, not that they lead to it. The wrong structures were fresh search results on each four-fifths; wrong structures that fit all the data were not themselves put to this test. And a fifth of the cases have fewer reflections than unknowns, where no score computed from the data can single out one structure.
- **The idea is Brünger’s.** He introduced the free R factor in 1992. In 1993 he showed on one protein at 1.8 Å that wrong arrangements of equal atoms fit as well as the correct one while their free R is higher, and proposed free R as a score for ab initio searches. What is added here is a measurement in a different setting: 60 small-molecule structures with measured data at 2.5 Å and about one reflection per unknown, where the separation was complete. His 1992 paper, not read here, had already refined a random arrangement of equal atoms to a low R.
- **Where the fit already works, cross-validation adds little.** Near three reflections per unknown (molecule known, 3.0 Å), the ordinary fit told right from wrong search results almost as well as the held-back score.
- **Cautions.** The wrong structures came from searches that minimised the fit, not from attempts to pass cross-validation. The true structure was refined from its published positions, because no free-atom search here reaches it, so this is a test of a selection rule and not a solver. An attempt to make it a solver did not succeed. A population search at 2.5 Å that kept the candidates scoring best on held-back data solved none of the 9 smallest structures, and came no closer than a control that kept the best-fitting ones (the best candidate ever seen had at most 42% of its atoms right in either). The first version of this search was faulty and was repaired after the third review; this is the repaired run. Two things it showed are worth more than the failure. When the true structure was placed in the starting population, ranking by held-back score kept it on top through every generation in 3 of 3 structures, while ranking by fit discarded it after one. And the search ranked by held-back score ended with wrong structures (15% to 31% of atoms right) whose R on a further held-back fifth was 0.09 to 0.33, as low as the true structure’s. So a search that selects on held-back data over many rounds does produce wrong structures that pass the test, and the complete separation reported above holds only for candidates that were not selected that way. The held-back score recognises a nearly right structure (0.13 for the true one, 0.47 with 85% of its atoms in place) but is nearly flat below that (0.60 to 0.68 from 70% in place down to none, on 20 structures), which suggests it gives a search little to climb. The true structure’s own score is also flattering: after the same annealing schedule the search uses, it rose to 0.3 to 0.4 in the three structures checked. Hydrogen atoms are not modelled, there are no confidence intervals, and the review was by AI agents, not crystallographers.
- **What this does to the earlier findings below.** The margin curve stands as a description of simulations. The thresholds drawn from it, and the word ambiguity for what happens below them, do not: the tests on measured data did not agree on a threshold, and the wrong structures found by search at low ρ are over-fits that fail on held-back data. Whether a wrong structure exists that fits all the data and would also pass was not tested.

The earlier findings, in the order they were made. They are kept as a record and should be read with the points above in mind: where they say a structure is not determined, or that a case is ambiguous, they mean that a search found a wrong structure fitting as well as the true one.

- **A margin curve.** For structures that are wrong in most of their atoms, the best achievable fit depends on the number of reflections per coordinate, written ρ, and hardly at all on the size of the structure. Between ρ = 1.5 and 4 it follows roughly 0.54 × exp(−3.57 / ρ). This comes from simulations of 8 to 20 atoms.
- **A mechanism.** The average misfit of wrong structures depends only on ρ, their spread shrinks as the data grow, and their number is assumed to grow exponentially with size, which was not measured. If that holds, these effects cancel, which would explain why size drops out.
- **A practical threshold.** With the roughly 10% error of a simple atomic model, the curve puts the limit near ρ = 2. For typical organic crystals treated without symmetry that is about 1.8 Å. The later tests on measured data did not reproduce this threshold consistently: the changeover appeared at 1.2 to 1.6 in one test, at 1.6 to 2.1 in another, and not at all in the blind test. The general idea of such a threshold is not new: Millane and Arnal (2015) report, from earlier work, that a ratio of data to unknowns above about 1.5 might be needed in practice for phasing electron density.
- **A blind test on 55 new structures.** Predictions were written down before any run. The rule held as a floor: below ρ = 1.6 the solver succeeded in 2% of cases. It did not hold as a guarantee: above ρ = 3 the solver succeeded in 47%, short of the predicted majority. One prediction, that wrong structures would usually fit as well as the true one at low ρ, was not confirmed.

Added on 22 December 2026, and reported in the section on the benchmark:

- **A benchmark.** 468 structures with measured data in five common space groups, with the information measure attached to every case, a scorer, a no-data control and a baseline.
- **With symmetry imposed, the changeover came lower than predicted.** On 60 of those structures, a wrong structure fitted as well as the true one in 21 of 63 cases below ρ = 1.6 and in none of 117 cases above it. All 21 were at 2.5 Å and none at 2.0 Å. The first version of this report gave 51 of 63 below 1.6 and 9 of 117 above; those figures came from a scaling error found in review and are withdrawn. Counting with symmetry raises ρ, by a factor of two where there is a centre of symmetry and by much less otherwise, which moves the resolution where ρ falls to 1.6 from about 1.9 Å to about 2.3 Å for the median structure.
- **With the molecule known, a similar changeover, and solutions at low resolution.** Treating each molecule as a rigid body with twistable bonds cuts the unknowns from about 48 to about 9. A wrong structure fitted as well as the true one in 31 of 36 cases below ρ = 1.6, in 3 of 15 between 1.6 and 2.1, and in none of 162 above. About half of the structures were solved at 2.0 to 3.0 Å, where the free-atom baseline solved none. The method is the established one from powder diffraction, and for a known molecule the count in reflections per unknown is, by construction, close to a score already used in protein crystallography. No new principle is claimed for this case.

**Reviewed and corrected on 22 December 2026.** Three AI reviewer agents checked the numbers, the science and prior work, and the code. They found a scaling error in the two benchmark tests, a wrong figure in this summary, claims that went beyond the evidence, and missing prior work. The tests were re-run and the report corrected. What changed is listed in the section “Review and corrections”. The limits that remain: the searches were light, so every margin is an upper bound; the samples are small; and the prior-work check is still not a systematic review.

The margin curve is empirical: it was fitted to simulations and has only a partial and unproven explanation. Every margin quoted is the best found by a finite search, so it is an upper bound, and these searches cannot prove that a structure is unique. It is not a theorem, and it does not solve the phase problem. It is an empirical estimate, for atomic models, of how the fit of the best wrong structure found grows with the amount of data. The fit to the data used is also not the right test at low ρ, as the cross-validation result above shows.

## Background

A crystal with N atoms in its repeating unit has 3N − 3 unknown coordinates once the arbitrary origin is fixed. A diffraction experiment to a resolution limit d yields M independent intensities. Their ratio,

ρ = M / (3N − 3),

is the number of measurements per unknown. Because M grows as the inverse cube of d, ρ rises quickly as resolution improves. For a typical organic crystal ρ is about 1.4 at 2.0 Å, 2.4 at 1.7 Å, 3.5 at 1.5 Å and 5.5 at 1.3 Å.

A counting argument says the problem needs ρ of at least 1. In practice the requirement is higher, because intensities carry measurement error and because any atomic model is an approximation. The practical rule of thumb in the field is that direct methods need data to about 1.2 Å. This study tries to replace the rule of thumb with a measured relation.

## Prior work and what it leaves open

The question of how many structures share the same intensities goes back to Patterson, who named such structures homometric. Four papers bear directly on the question this study began with. The work closest to its main result, by Brünger, is described in the section on cross-validation. All four were read in full.

| Paper | What it establishes | What it leaves open |
| --- | --- | --- |
| Shkel, Lee and Tsodikov, Acta Cryst. A67, 292 (2011) | Exact algebra for a one-dimensional crystal with fewer than five atoms and the minimum number of intensities. At most two structures for four atoms. | States that studies of stability under experimental error “are yet to be carried out.” |
| Al-Asadi, Leggas and Tsodikov, Acta Cryst. A70, 354 (2014) | Counts algebraic solutions at exactly the minimum of data, ρ = 1, using Bernstein’s theorem. The count grows at least exponentially with size. | No error, no data beyond the minimum, complex rather than physical solutions. |
| Leggas and Tsodikov, Acta Cryst. A71, 319 (2015) | Computes all solutions in three dimensions for two to four atoms. Physical solutions are far fewer than the bound, and one extra exact intensity removes the ambiguity. | No proof, no error, nothing beyond four atoms. |
| Fischer, Kirfel and Zimmermann, Z. Kristallogr. 220, 643 (2005) | Introduces quasi-homometric structures: different structures that cannot be told apart within experimental error. One-dimensional examples with two and three atoms. | No relation between ambiguity and amount of data. Says a systematic study “is still pending.” |

So the count of exact solutions at the minimum is known, and the idea of error-induced ambiguity has a name. What was not found in these papers, or in a wider search, is a measurement of how the margin against wrong structures grows with data, for structures of realistic size in three dimensions. That is the gap this study addresses. The search was not exhaustive, and later papers in the Fischer series were read only as abstracts.

**Added after review: earlier work on counting constraints.** Comparing the number of independent data with the number of unknowns is an old idea, and the first version of this report should have cited the work below. A reviewer pointed it out. Elser and Millane (2008), Millane and Arnal (2015) and Read, Oeffner and McCoy (2020) have since been read in full. The other entries were checked against abstracts only.

- *Continuous densities.* Miao, Sayre and Chapman (1998) argued that intensities sampled at the Bragg positions leave the phase problem underdetermined by a factor of two. Elser and Millane (2008) defined the constraint ratio and derived a necessary condition for uniqueness from the support of the object and the group over which its diffraction pattern is averaged. Millane and Arnal (2015) characterised the crystallographic problem by a constraint ratio that depends on the size and symmetry of the molecule and of the cell. Their constraint ratio Ω is the number of independent data divided by the number of parameters describing the object “at the resolution of the data”, with uniqueness expected when Ω exceeds 1. The ratio ρ used here is an analogous count under a different constraint, and the two must not be equated. Ω counts density samples, so data and unknowns grow together with resolution: for a crystal with no solvent Ω is 1/2, or 1 with a centre of symmetry, at every resolution, which is the case for the small-molecule crystals studied here. ρ counts atomic coordinates, whose number does not grow with resolution. It exceeds 1 only because the structure is assumed to be made of atoms, a constraint those papers place outside Ω. ρ also takes the atom types as known and does not count the scale factor or the assumed thermal motion. The 2015 paper also states the practical point made in this report: because of errors and missing data, a value of Ω “greater than about 1.5 might be needed for ab initio phasing in practice”, citing Liu and co-workers (2012) and Millane and Lo (2013). That figure comes from density-modification methods on protein data and is not a threshold for atomic models. So the general idea of a threshold in data per unknown somewhat above 1 is prior work; counting reflections against atomic coordinates goes back to the papers in the table above. What this report adds is narrower: the count for atoms at limited resolution, a measured curve for how well the best wrong structure fits as the ratio grows, and tests on measured small-molecule data. The 2015 paper also uses the argument relied on here, that a search which often converges to wrong solutions indicates non-uniqueness, with the difference-map algorithm on small two-dimensional objects. Their version is stricter than the one here: exact convergence on error-free data. Just above Ω = 1 their algorithm failed to converge at all, which they read as a limit of the algorithm and not as ambiguity.
- *Random measurements.* Maillard, Loureiro, Krzakala and Zdeborová (2020) prove sharp thresholds in the ratio of measurements to unknowns for phase retrieval with random sensing matrices, and a gap between what is possible in principle and what known fast algorithms reach. The setting is not crystallography, but the pattern found in this study, a floor in data per unknown with solvers falling short above it, has the same form.
- *Practice.* The 1.2 Å rule comes from Sheldrick (1990), and Morris and Bricogne (2003) gave it a structural explanation. Wilson (1950) gave the largest likely R for a wrong structure, the classical reference for the random-structure value quoted in the next section. Read, Oeffner and McCoy (2020) measure the information gained by observing each reflection.

## Method

**Model.** N equal point atoms at random positions in a cubic cell with no symmetry imposed. The data are the M lowest-resolution intensities, computed without error.

**Misfit.** For a trial structure, R is the sum of absolute differences between trial and true amplitudes, divided by the sum of true amplitudes. R = 0 is a perfect fit. A random structure gives R near 0.6.

**Search for competitors.** Each trial structure is refined by least squares to the nearest local minimum of the misfit. Three sources of trials are combined: random starting structures, the true structure with one to several atoms moved to random positions, and chains of moves that start from the best competitors found so far and keep improvements.

**Excluding the true structure.** A trial counts as the true structure if it also reproduces reflections beyond those used in the fit. Those trials are discarded.

**Distance from the truth.** Each remaining competitor is aligned to the true structure over all origin shifts and both hands. Its distance is the fraction of atoms lying more than 0.5 Å from any true atom, for a cell with 18 Å³ per atom. Competitors are then grouped by that fraction.

**The margin** at a given ρ is the lowest R found among competitors in a group. Because no search is exhaustive, every margin reported here is an upper bound on the true value.

## Results from simulation

### Globally wrong structures: the margin depends on ρ, not on size

Best fit achieved by a structure with more than half its atoms misplaced. Each entry is the median over 6 random structures, about 1,500 trials each.

| ρ | 8 atoms | 12 atoms | 16 atoms | 20 atoms | 0.54 × exp(−3.57/ρ) |
| --- | --- | --- | --- | --- | --- |
| 1.2 | 0.9% | 1.6% | 1.4% | 1.7% | 2.8% |
| 1.5 | 4.5% | 5.6% | 4.6% | 5.6% | 5.0% |
| 2.0 | 9.5% | 10.0% | 10.1% | 10.7% | 9.1% |
| 2.5 | 13.5% | 13.8% | 14.7% | 15.1% | 12.9% |
| 3.0 | 16.2% | 16.9% | 17.0% | 17.9% | 16.4% |
| 4.0 | 20.5% | 21.7% | 23.0% | 23.8% | 22.1% |

Across a 2.5-fold range of size the margin at fixed ρ changes by 10 to 24% for ρ of 1.5 to 4, and nearly doubles at ρ = 1.2, where the values are small. The slight rise with size is probably the search becoming less effective for larger structures. The formula in the last column is a two-parameter fit made after seeing the data. It describes ρ from 1.5 to 4 and overestimates the margin at 1.2, where the margin must fall to zero as ρ approaches 1.

### Nearly right structures: the margin shrinks with size

When the search is seeded at the true structure, the closest competitor at high ρ is the true structure with a single atom misplaced. Its margin follows about 0.47 / √N at ρ of 3 to 4: 16.2%, 14.1%, 12.6% and 10.5% for 8, 12, 16 and 20 atoms at ρ = 4. This is expected, since one misplaced atom changes each amplitude by an amount of order 1/√N relative to its size. Such competitors give nearly correct phases and are repaired by ordinary refinement, so they do not limit structure solution.

### The crossover

Globally wrong structures fit as well as nearly right ones only at ρ of about 1.2 to 1.5. Above that, the closest competitors are near the truth. Below it, the data no longer point toward the answer.

### Effect of search effort

For 8 atoms, raising the number of random trials from 100 to 10,000 lowered the best globally wrong fit from 17.2% to 14.1% at ρ = 3 and from 10.6% to 8.7% at ρ = 2, after which it stopped falling. The tables above may therefore be high by 15 to 20% in relative terms.

## Why the curve does not depend on size

Two measured facts and one assumption combine into a possible explanation.

1. **The typical wrong structure.** When a search stalls in a wrong local minimum, the average misfit depends only on ρ. It follows about 0.36 × (1 − 1/ρ): measured 6, 11, 17.5, 22, 25.5 and 29% at ρ = 1.2, 1.5, 2, 2.5, 3 and 4, against 6, 12, 18, 22, 24 and 27% from the formula. The same values appear for 8, 12, 16 and 20 atoms. The factor (1 − 1/ρ) is the fraction of measurements left over after the coordinates have absorbed what they can.
2. **The spread.** For one target structure, the spread of misfits among wrong minima shrinks as one over the square root of the number of reflections. The product of spread and √M was 0.26, 0.29 and 0.30 for 8, 12 and 16 atoms at ρ = 3. This rests on one value of ρ. A reviewer who pooled all the runs did not find the product constant, so this is the weakest of the three steps.
3. **The number of wrong minima** is assumed to grow exponentially with the number of atoms. This was not measured here. The 2014 paper in the table above shows such growth only for algebraic solutions at the minimum of data. The nearest measurement is by Shankland and co-workers (2010), who ran two million local minimisations from random starts for each of two molecular crystals with 13 and 15 unknowns and found about 200,000 distinct stationary values of the misfit in each (minima and saddle points together), with the true structure reached about once in 5,000 to 10,000 starts. That is the same way of sampling wrong minima as used here, for molecules and powder data. It does not test how the number grows with size.

The best wrong structure is the lowest draw from a distribution with fixed mean, a width proportional to 1/√N, and a number of draws exponential in N. For a bell-shaped distribution the lowest of e^(sN) draws lies √(2sN) widths below the mean. The √N cancels, leaving a quantity that depends only on ρ. This is the structure of the random energy model from statistical physics.

The explanation is qualitative. The low tail of the measured distribution is thinner than a bell curve, so the argument does not yet yield the margin values. A second approach, balancing the probability that a random structure fits against the number of candidate structures, gives the right shape and magnitude only if the assumed number of candidates per atom varies with ρ, so it predicts nothing on its own. Deriving the curve remains open.

## Real data: five structures

The first check used measured intensities for five triclinic organic crystals from the Crystallography Open Database, each with about 20 non-hydrogen atoms in the cell. For each resolution, the published structure was refined as point atoms against the measured data, and wrong structures were sought by simulated annealing.

| Resolution | ρ | True structure misfit | Best wrong structure misfit | Curve |
| --- | --- | --- | --- | --- |
| 2.0 Å | 1.3 to 1.6 | 5 to 11% | 5 to 11% | 4 to 6% |
| 1.7 Å | 2.2 to 2.7 | 6 to 12% | 12 to 21% | 11 to 14% |
| 1.5 Å | 3.3 to 3.9 | 9 to 12% | 22 to 27% | 18 to 22% |
| 1.3 Å | 5.1 to 6.1 | 12 to 15% | 21 to 34% | 27 to 30% |

The true structure misfits by about 10% at every resolution, because real atoms are not points. Wrong structures follow the shape of the curve only loosely: case by case, the best wrong fit ranged from 0.74 to 2.3 times the value from the curve. A light search and model error would both push it above the curve. The gap between right and wrong opens near ρ = 2, where the curve crosses 10%. At 2.0 Å wrong structures fit better than the truth for two of the five crystals.

These five structures had been used earlier in the project, so this is a consistency check and not a prediction.

## Blind test on 55 new structures

**Design.** Fifty-five structures were drawn by a seeded random shuffle from database entries not used before: triclinic, containing only carbon, hydrogen, nitrogen and oxygen, with 22 to 38 non-hydrogen atoms in the cell and measured intensities deposited. The predictions were written to a file before the solver or the ambiguity search was run on them. The rule under test: the data determine the structure when ρ is at least 2.1.

**Solver.** Each structure was cut to six resolutions from 2.0 to 1.5 Å, giving 330 cases. Each case was run from four random starts with an iterative projection solver based on the rank of Karle-Hauptman matrices, an implementation of a method published by van der Plas, de Graaff and Schenk in 1998. The answer with the lowest misfit was taken, with no reference to the true structure. A case counts as solved when that answer has a mean phase error under 25°.

| ρ | Cases | Solved | Answer wrong (over 30°) |
| --- | --- | --- | --- |
| below 1.6 | 61 | 1 (2%) | 55 (90%) |
| 1.6 to 2.1 | 100 | 6 (6%) | 88 (88%) |
| 2.1 to 2.6 | 65 | 11 (17%) | 47 (72%) |
| 2.6 to 3.0 | 38 | 10 (26%) | 25 (66%) |
| 3.0 to 3.5 | 41 | 20 (49%) | 14 (34%) |
| above 3.5 | 25 | 11 (44%) | 12 (48%) |

**Ambiguity search.** At 2.0, 1.7 and 1.5 Å, the refined true structure was compared with wrong structures found by two annealing runs, 165 cases in all.

**Scorecard**

| Prediction | Outcome | Verdict |
| --- | --- | --- |
| Below ρ = 1.6 the solver’s answer is wrong in at least 90% of cases | 55 of 61, 90% | Held, at the limit |
| Below ρ = 1.6 the solver succeeds in under 10% | 1 of 61, 2% | Held |
| Above ρ = 2.1 the true structure fits better than every wrong structure found | 100 of 100 | Held, but the search was light |
| Above ρ = 3 the solver succeeds in over 50% | 31 of 66, 47% | Missed narrowly |
| Below ρ = 1.6 a wrong structure usually fits at least as well as the true one | 4 of 47 with the light search. 1 of 8, plus 2 ties, with a search three times longer | Not confirmed |

Two disclosures. Solver output for three of the 55 structures was seen before the run settings were reduced for speed, and the predictions file records this. The solved fraction above ρ = 3.5 rests on 25 cases.

## A benchmark, and two further tests of the curve

This section was added on 22 December 2026, after the blind test. Throughout it, “ambiguous” means only that a search found a wrong structure that fits the fitted data as well as the true one; the later section on cross-validation shows such structures fail on held-back data. It reports a benchmark built from 468 structures, one of which (COD 2201391) was also in the blind test, and two tests of the curve made on it. Everything here was run after the curve was stated, but none of it was pre-registered.

### The benchmark

A pilot test set for solving structures at reduced resolution from measured data: 468 published organic crystals containing only carbon, hydrogen, nitrogen and oxygen, in the five most common space groups (P-1, P2₁2₁2₁ and P2₁/c with 110 each, P2₁ with 97, C2/c with 41). Each is cut at 2.5, 2.0, 1.7, 1.5 and 1.2 Å, with the full data to 0.84 Å kept as a reference. Every case carries its number of reflections per unknown and the margin predicted by the curve. The set comes with a scorer, a control in which the intensities are shuffled so that the structural information is destroyed, and one baseline.

The baseline, charge flipping followed by peak picking, solved 79% of structures at full resolution, 6% at 1.2 Å and none from 1.5 Å down. On the control it solved 0 of 117. A short search found no existing open benchmark with measured single-crystal data at reduced resolution, an information measure per case, and a no-data control. That search covered two recent papers in detail and was not exhaustive. The no-data control is not new as an idea: a reviewer reports that the XDXD paper (Zhao and co-workers, arXiv 2510.17936) includes a run of its model without diffraction data. That paper was read here only as an abstract.

### Counting with symmetry changes the numbers

When the crystal symmetry is used, the unknowns are the coordinates of one asymmetric unit and the data are the symmetry-unique reflections. Counted this way the median ρ at 2.0 Å is 2.5, against 1.4 when symmetry is ignored. The gain comes mostly from centres of symmetry: at 2.0 Å, ρ doubles in the centrosymmetric groups (P-1, P2₁/c, C2/c) and rises by about a sixth in P2₁ and about 40% in P2₁2₁2₁. Millane and Arnal (2015) show that symmetry without a centre removes data and unknowns in equal proportion, while a centre of symmetry doubles the ratio. The doubling agrees with that. The smaller rise in the other two groups does not follow from their result; it shrinks at higher resolution (to 6% and 16% at 0.84 Å), so it is probably an effect of the small number of reflections, where those lying on symmetry elements are a sizeable share. The earlier sections of this report ignore symmetry, as the solver used there did. With symmetry, only 21 of the 468 structures fall below ρ = 1.6 at 2.0 Å, while 435 do at 2.5 Å.

### Test 1: the curve with symmetry imposed

For 60 structures, 12 from each space group, wrong structures were sought at 2.5, 2.0 and 1.7 Å by annealing the atoms of the asymmetric unit with every symmetry copy generated. A structure counts as wrong when fewer than half its atoms are within 0.5 Å of a true atom. The published structure was refined in the same point-atom model for comparison.

The figures below are from a re-run made after review. The first version did not correct the measured amplitudes for their fall-off with resolution whenever a case had fewer than 160 reflections. That made the true structure fit worse than it should, a median R of 0.14 where the corrected value is 0.06 for ρ of 1.6 to 2.1, and so overstated how often a wrong structure won. The amplitudes are now divided by the fall-off expected from the atomic scattering factors of the cell contents and a typical thermal motion (B = 4 Å²), which uses nothing from the true structure.

| ρ (symmetry used) | Cases | A wrong structure fits at least as well as the true one | True structure R, median | Best wrong R found, median | Curve |
| --- | --- | --- | --- | --- | --- |
| below 1.2 | 21 | 15 (71%) | 0.030 | 0.022 | 0.015 |
| 1.2 to 1.6 | 42 | 6 (14%) | 0.044 | 0.061 | 0.043 |
| 1.6 to 2.1 | 15 | 0 | 0.058 | 0.137 | 0.084 |
| 2.1 to 3.0 | 46 | 0 | 0.077 | 0.212 | 0.144 |
| 3.0 to 4.0 | 22 | 0 | 0.089 | 0.253 | 0.186 |
| above 4.0 | 34 | 0 | 0.111 | 0.348 | 0.248 |

The changeover lies between ρ = 1.2 and 1.6. That is lower than the 1.6 to 2.1 the curve predicted, and lower than the first version of this test reported. By resolution, a wrong structure won in 21 of 60 cases at 2.5 Å and in none at 2.0 or 1.7 Å. Below ρ = 1.6 the space groups without a centre of symmetry did worse: a wrong structure won in 15 of 27 such cases, against 6 of 36 for the centrosymmetric groups.

Two things account for the lower changeover. The true structure fits better than the 10% assumed when the threshold was derived: 3 to 6% below ρ = 2.1 once the amplitudes are scaled properly. And the best wrong structures found fit worse than the curve says they could, by a factor of 1.4 to 1.6 above ρ = 1.6, which is the direction a light search errs in.

**Limit.** The search was light: three starts per case, and it reached the true structure in only 3 of the 180 cases. A stronger search would find better-fitting wrong structures, so the counts of wins by wrong structures are lower bounds, and the true changeover may lie higher than this table shows. This test cannot show that any structure is uniquely determined. An earlier remark that a longer search on one structure at 2.0 Å found a wrong structure at R = 0.144 against 0.121 for the true one was made before the scaling fix and has not been repeated.

### Test 2: the curve when the molecule is known

If the molecule is known, the unknowns shrink to its position, its orientation and the twist about each rotatable bond: a median of 9 numbers per structure in this sample, against 48 atomic coordinates. Searching over those numbers is the direct-space method long used for powder diffraction, in programs such as DASH and FOX. The method is not new and no claim is made for it here.

On the same 60 structures, with four random starts each and the start with the lowest R taken as the answer:

| Resolution | Solved, molecule known | Solved, free atoms (charge-flipping baseline) |
| --- | --- | --- |
| 2.0 Å | 35 of 60 (58%) | 0 |
| 2.5 Å | 34 of 60 (57%) | 0 |
| 3.0 Å | 29 of 60 (48%) | not run |
| 4.0 Å | 5 of 58 (9%) | not run |

These figures are from the re-run after the scaling fix described under test 1; the first version gave 29, 35, 27 and 2. In 103 of the 104 cases where some start reached the true structure, it was also the start with the lowest R. The exception was at 4.0 Å. Success fell with flexibility: at 2.0 and 2.5 Å it was 96% for 5 to 7 unknowns, 72% for 8 to 10, 9% for 11 to 14, and 0 of 4 cases for 15 or more.

Before the fix, re-running the 25 failures at 2.5 Å with twelve more starts solved 13 of them, which gave 48 of 60 (80%) with 16 starts. Replica exchange with the same number of moves solved 11, so the more elaborate search gave no advantage. That re-run has not been repeated with the fix.

The count behind it, with ρ taken as reflections per rigid-body and twist parameter:

| ρ (molecular unknowns) | Cases where a wrong structure was found | A wrong structure fits at least as well as the true one |
| --- | --- | --- |
| below 1.2 | 16 | 16 |
| 1.2 to 1.6 | 20 | 15 |
| 1.6 to 2.1 | 15 | 3 |
| above 2.1 | 162 | 0 |

In a further 25 cases above ρ = 2.1 no start ended in a structure that counts as wrong, so there was nothing to compare. The changeover here lies between 1.6 and 2.1, higher than for free atoms with symmetry in test 1. It is probed almost entirely at one resolution: 32 of the 34 ambiguous cases are at 4.0 Å and the other two at 3.0 Å, so in this test ρ cannot be separated from resolution. Above the changeover the best wrong structure found fits 12 to 19% worse than the curve allows: medians of 0.165, 0.227, 0.291 and 0.378 against 0.139, 0.193, 0.249 and 0.339 from the formula, for ρ of 2.1 to 3, 3 to 4, 4 to 6 and 6 to 10.

**Do the tests agree?** Only roughly. A changeover from ambiguous to unambiguous appeared in both benchmark tests, between 1.2 and 2.1 reflections per unknown: at 1.2 to 1.6 for free atoms with symmetry and at 1.6 to 2.1 for whole molecules. In the blind test on triclinic structures without symmetry, the true structure still fitted best in 43 of 47 cases below 1.6, so no changeover was seen there in the range tested. An earlier version of this report said the same threshold had appeared under three ways of counting the unknowns. The evidence does not support that statement and it is withdrawn. What the tests do share is that above about 2 reflections per unknown no wrong structure was found that fits as well as the true one. With searches this light, that is an observation and not a proof of uniqueness.

**Limits of test 2.**

- The shape of each molecule, including its rings, bond lengths and angles, was taken from the published structure. That is the usual shortcut in tests of such methods and is easier than starting from a drawn molecule.
- The search was light: four starts per case, sixteen for the re-run failures.
- Hydrogen atoms and thermal motion were left out, and the sample is 60 small structures.
- The literature check for prior statements of this threshold was short: four searches and three papers read. It found rules of thumb, such as data “to at least 2.5 Å” for one drug molecule (Shankland, 2004), and no statement in terms of data per unknown. Two relevant papers on this kind of search were not read at first: a study of how to tune the annealing in DASH, and a benchmark method for global optimisation in powder structure solution by Shankland, Markvardsen and co-workers (2010). The second has since been read in full. It contains no threshold in data per unknown; its bearing on this report is noted in the section on why the curve does not depend on size. A second check, made later, read a summary of the first of those two papers and found the closest prior work in protein crystallography; see the note on prior work below.

**Follow-up on the first limit: molecules built from their diagrams.** The test was repeated without borrowing the molecular shape from the answer. Only the bonding, bond orders and stereochemistry were read from the published structure, which is what a chemist’s drawing holds. Fresh three-dimensional models were then built with standard chemistry software (RDKit: distance geometry, then a force-field relaxation). A single built model often had the wrong ring pucker, so up to eight distinct shapes were kept per molecule and the starts cycled through them. Of the 60 structures, 49 could be built this way; the other 11 are salts or have a molecule on a symmetry element.

| Resolution | Solved, built shapes, 8 starts | Solved, published shape, 4 starts |
| --- | --- | --- |
| 2.0 Å | 34 of 49 (69%) | 33 of 49 |
| 2.5 Å | 29 of 49 (59%) | 31 of 49 |
| 3.0 Å | 33 of 49 (67%) | 27 of 49 |

These figures are from the re-run after the scaling fix; the first version gave 32, 33 and 33 for built shapes. The result does not depend on taking the shape from the answer. Solved structures fit slightly worse with built shapes (R higher by 0.01 in the median), and in none of the 141 cases did a wrong structure fit as well as the published one, and whenever a start reached the right structure it had the lowest R. The test was not run at 4.0 Å, where most of the ambiguity in the published-shape test lies. The comparison is not at equal effort, eight starts against four, and the bonding and stereochemistry still come from the published structure.

**Note on prior work for test 2.** A second literature check changed the picture of what is new.

- *Closest prior work.* In protein crystallography, Oeffner, Afonine, Millán, Sammito, Usón, Read and McCoy (Acta Cryst. D74, 245, 2018) give an empirical rule for placing a known model by molecular replacement: a log-likelihood gain of about ten times the number of degrees of freedom is enough to be confident of a correct placement (about 60 for the usual six, 50 in polar space groups, 30 in P1). The expected gain can be computed beforehand from the number of reflections, the fraction of the scattering the model accounts for and its expected error. That is already a threshold in information per unknown, for rigid-body placement, and it accounts for model error, which the rule in this report does not.
- *Powder diffraction.* Kabova, Cole, Korb, López-Ibáñez, Williams and Shankland (J. Appl. Cryst. 50, 1411, 2017) test DASH on about a hundred structures. They report that success falls steeply with the number of degrees of freedom, especially torsions, and name resolution and number of reflections as fundamental factors, without giving a ratio or threshold.
- *What remains distinct here.* The count needs no model, a changeover was also seen for free atoms with symmetry, where no model exists, and the simulations give a curve for the fit of the best wrong structure. Whether this adds anything beyond the 2018 rule in the case of a known molecule is an open question that a crystallographer familiar with that work should judge.
- *Still not done.* The 2018 paper and the related paper by McCoy and co-workers (PNAS, 2017) have now been read from the full texts. The 2017 paper is where the rule originates: it shows from about 22,000 trials that the gain needed for a confident placement scales with the number of degrees of freedom of the search, about 60 for six, and it expects half as much for the three of a single atom. That is a requirement stated per unknown, nine years before this report. The search covered about a dozen queries in total and is not a systematic review.

**Direct comparison with the 2018 score.** The expected log-likelihood gain was computed for the 238 molecule-known cases, under assumptions chosen here and not taken from a program: a complete and accurate model (97% of the scattering, 0.2 Å error), no solvent term, and centric reflections handled by an extension of the paper’s formula. Under those assumptions every reflection carries nearly the same gain, about 0.8 units, so the gain per degree of freedom is about 0.8 times ρ by construction. The agreement that follows is arithmetic and not an independent finding. The logarithms of the two measures correlate at 0.996. They predict equally well: an area under the curve of 0.992 for both in telling ambiguous from unambiguous cases, on the 213 cases where a wrong structure was found, and 0.77 against 0.76 for predicting a solution.

So for a known molecule, reflections per unknown is the 2018 score in other units and not a new principle. A real comparison would need models with realistic errors and missing parts, where the two measures differ. That was not done. An earlier version of this report set the gain at which ambiguity ended here, below 2 per degree of freedom, against the 10 that the 2018 paper gives as sufficient. That comparison was not valid and is withdrawn: the 2018 figure is a criterion for trusting a search result, not a threshold for ambiguity. Neither measure says much about whether the search will succeed, which depends on the number of unknowns and the effort spent.

### What did not work

Three attempts to solve structures by moving free atoms with symmetry imposed failed on a nine-atom test structure at 2.0, 1.7 and 1.5 Å: annealing ten times longer, replica exchange, and fitting coarse data first. At 1.7 Å the true structure fits clearly best (R = 0.20 against 0.275 for the best structure found), so the data appear to favour the right answer, but a random walk over free atoms does not reach it. These figures were obtained before the scaling fix, and the value for the true structure was not saved to a results file.

## Cross-validation: do the data recognise the true structure?

This section was added on 23 December 2026. It reports the runs that came out of the second review, and it is now the main result of the report. In the sections above, a case is called “ambiguous” when a search found a wrong structure that fits the data as well as the true one. The runs here show that such wrong structures are over-fits: they fail on data they were not fitted to.

**The idea and whose it is.** Fit a model to part of the data and judge it on the rest. This is the free R factor of Brünger (1992). In his 1993 paper (Acta Cryst. D49, 24–36, read in full) he did the following for one protein, penicillopepsin, with data from 6 to 1.8 Å. He replaced the model by unrestrained equal atoms placed at the known atomic positions, heated them by simulated annealing to temperatures up to 3000 K, and refined. The ordinary R stayed about constant while the phase error grew, so there are many false minima with R as low as the correct one. The free R, on a single held-back tenth of the data, was lowest for the correct arrangement and followed the phase error. He concluded that free R is a much better measure than R for telling correct from incorrect arrangements of the atoms, proposed it as a score for ab initio searches with such models, and noted that the computing of the time ruled out scoring all arrangements by brute force for a protein. His 1992 paper, not read here, had already refined a random arrangement of equal atoms to a low R. So the observation and the proposed use are both his. What is added here is a measurement in another setting: 60 small-molecule structures with measured data, 2.5 Å, about one reflection per unknown, symmetry imposed, and all five parts of the data held back in turn. His “correct” arrangement is defined as here, by refining from the known positions, so both studies give the true structure that advantage.

A short search of the roughly 520 papers that cite his, by words in their titles and abstracts, found no test of his proposal for structures solved from scratch at low resolution. It found related work that uses other measures to recognise a correct solution among many trials (for example the figure of merit of Burla and co-workers, 2017) and ab initio work with loose atoms (Scheres and Gros, 2001 to 2004), none of which was read. Programs for locating heavy atoms have long ranked trial solutions on reflections left out of the phasing (the correlation on weak reflections in SHELXD, stated from memory), and a complete five-fold cross-validation for small molecules was described by Luebben and Gruene (2015). The search covers only papers whose abstracts are indexed, so a test may exist that it missed.

### Run 1: free atoms at 2.5 Å, data split in five

The 60 structures of Test 1, with symmetry imposed. The reflections inside the 2.5 Å cut were split at random into five parts. Each part in turn was held back while the search (3 random starts) and the refinement of the published structure used the other four. Nothing beyond 2.5 Å was used. ρ is 0.5 to 1.6 on the full data and 0.4 to 1.3 on the four-fifths fitted. About 12 reflections were held back each time.

|  | Refined published structure | Wrong search results |
| --- | --- | --- |
| Fits the fitted four-fifths at least as well as the other |  | 237 of 300 runs |
| Does as well as the published structure on the held-back fifth |  | 1 of 900 results |
| Held-back R averaged over the five parts, median | 0.13 | 0.69 (best-fitting result of each part) |
| Range over the 60 structures | 0.06 to 0.29 | 0.48 to 0.80 |
| Without a centre of symmetry (24), median | 0.11 | 0.62 |
| With a centre of symmetry (36), median | 0.14 | 0.72 |

The two ranges do not overlap. The figure for wrong results averages five different structures, one from each part, so it describes what the search produces and not one candidate.

### Run 2: the shell beyond the cut held back

Two earlier runs held back the reflections just beyond the cut (down to 0.8 times the cut) in place of a part of the data inside it.

| Test | Cases where a wrong structure fits as well as the true one | Of those, also on the held-back shell | Held-back R, true structure | Held-back R, wrong |
| --- | --- | --- | --- | --- |
| Free atoms, 2.5 Å, 10 starts | 25 of 60 | 0 | 0.18 (median) | none below 0.38 |
| Molecule known, 4.0 Å, 10 starts, overlaps excluded | 25 of 60 | 0 | 0.11 (median) | 0.63 (median of best-fitting; 0.43 to 0.89) |

The held-back shell is extra data, so this run does not show that the data inside the cut would have been enough. Run 1 was made to answer that.

### Run 3: the molecule-known search at 3.0 Å, data split in five

Here the search does reach the true structure, and ρ is about 3, so right and wrong search results can be compared directly. Of 900 results, 131 were right (at least 80% of atoms within 0.5 Å), 728 wrong (under 50%) and 41 in between, counted as neither. About 7 reflections were held back each time.

| Rule | Right results passing | Wrong results passing |
| --- | --- | --- |
| Fitted R below 0.10 | 102 of 131 | 40 of 728 |
| Fitted R below 0.15 | 129 of 131 | 130 of 728 |
| Held-back R below 0.25 | 115 of 131 | 21 of 728 |
| Held-back R below 0.30 | 122 of 131 | 38 of 728 |

Within a run, the lowest fitted R picked a right result in 85 of the 88 runs that had one, and the lowest held-back R in 86. So where the fit already tells right from wrong, the held-back score adds no gain that this test can detect. Most wrong results that passed a held-back threshold came from parts with 6 or fewer held-back reflections.

### Run 4: a search steered by the held-back score

A population of 16 free-atom structures was evolved for 10 generations at 2.5 Å on the 9 smallest structures (8 to 12 atoms). In each generation the data were split afresh into three fifths for fitting, one fifth for ranking and one fifth for reporting. The four best-ranked candidates were kept, refined at zero temperature, and each gave three children with 30% of the atoms moved to random positions. One version ranked by R on the ranking fifth, a control ranked by the fitted R, and both started from the same population.

|  | Ranked by held-back R | Ranked by fitted R |
| --- | --- | --- |
| Structures solved, of 9 | 0 | 0 |
| Most atoms right in any candidate ever seen | 42% | 42% |
| Atoms right in the final answer | 15% to 31% | 17% to 21% |
| R of the final answer on the reporting fifth | 0.09 to 0.33 | 0.49 to 0.97 |
| True structure placed in the starting population (3 structures) | stayed on top in every generation, 3 of 3 | discarded after one generation, 3 of 3 |

Three things follow. The held-back score keeps a right answer once the population has it, and the fit does not. Neither version finds the answer from random starts. And the version ranked by held-back R ends with wrong structures whose R on a further held-back fifth is as low as the true structure’s: selecting on held-back data over many rounds over-fits that data too, because every reflection is used for ranking in some generation. So the clean separation of Run 1 holds for candidates that were not selected this way, and does not carry over to a search that is.

A check on why the search gets no help (20 structures): with the published structure refined on four-fifths, the held-back R is 0.13. With 85% of its atoms kept and the rest moved to random positions it is 0.47, and from 70% kept down to none it is 0.60 to 0.68. The score separates a nearly right structure from the rest but barely distinguishes a half-right one from a random one.

### What this shows and what it does not

- It shows that the wrong structures these searches find at about one reflection per unknown are over-fits, and that the same data, used as a held-back test, recognise the refined true structure among them.
- It does not show that the data lead to the true structure. No free-atom search here finds it.
- The true structure is refined gently from positions that came from the full data. Given the search’s own annealing, in three structures checked, its held-back R rose from about 0.1 to 0.3 to 0.4.
- Wrong structures that fit all the data in the cut were never themselves put to the test. The wrong results in Run 1 are new searches on each four-fifths.
- A fifth of the cases in Run 1 have fewer reflections than unknowns. There no score computed from the data can single out one structure, and what the test shows is only that the published one is consistent with data it was not fitted to.
- Hydrogen atoms are not modelled, there are no confidence intervals, and results from the same structure are not independent.

Files, in `benchmark/` of the repository: `symmetry_margin_crossval.py`, `symmetry_margin_checked.py`, `molecule_search_checked.py`, `molecule_search_crossval.py`, with summaries under `results/`; `experiments/cv_steered_search.py` and `experiments/cv_gradient.py` with their outputs.

## What failed, and limits

**The rule is a floor, not a guarantee.** Success rises steadily with ρ and is essentially absent below 1.6. But above the threshold the solver still fails in more than half the cases on these 22 to 38 atom structures. There the solver is the limit, not the information in the data.

**An earlier claim did not generalise.** On two 20-atom crystals at 2.0 Å, wrong structures fit the measured data better than the true one. On the 55 larger structures the true structure was usually still the best fit at low ρ. The gap was small, with a median of 3.4 percentage points of R and a range from −3.9 to +11.1, and it narrowed as the search was strengthened, which is what the curve predicts for ρ near 1.4. A thin margin is not an absent one. A stronger solver, or one with prior knowledge of chemistry, could in principle still succeed at 2 Å. Recent machine-learning methods claim exactly that.

**Margins are upper bounds.** No search used here is exhaustive. More effort lowered the margins by 15 to 20% in the one case where it was tried. In the tests on measured data the search for wrong structures almost never reached the true structure either, which shows how far from exhaustive it is. So a statement here that the true structure “fits best” means only that nothing better was found, and the thresholds could lie higher than reported.

**The fitted formula is descriptive.** It has two parameters fitted to five points after the fact, and it is wrong near ρ = 1.

**No theorem.** The mechanism explains size independence in outline. Neither the 0.36 × (1 − 1/ρ) relation for typical wrong structures nor the margin curve has been derived.

**Narrow scope.** Simulations used equal point atoms at random positions with no symmetry and no error. Real-data tests used small organic crystals of carbon, hydrogen, nitrogen and oxygen: triclinic in the blind test, five common space groups in the later benchmark tests. Heavy atoms, disorder, proteins and solvent were not tested. Two crystals with a sulfur or bromine atom in the first set were easier than the curve suggests.

**Other directions tried and dropped.** Earlier in the project, three attempts to push the solver to lower resolution with chemical knowledge failed: a bond-geometry constraint inside the iteration, imposing the inversion symmetry, and treating protein residues as single scatterers on calculated data for crambin.

## What this is useful for, and next steps

**A yardstick for low-resolution claims.** Given a crystal’s atom count and resolution, ρ is known before any phasing is attempted. The margin curve then gives a rough guide, good to about a factor of two on measured data, to how accurate the data and model must be for the intensities alone to identify the structure. That was the intended use. It is not supported as it stands: the thresholds derived from the curve were not reproduced on measured data, so the curve cannot be used to judge where another method’s answer comes from. The no-data control in the benchmark measures that directly and does not depend on the curve.

**Planning experiments.** The ratio ρ gives a rough count of how much additional data a given crystal could gain, whether from higher resolution, from several crystal forms, or from measurements between the Bragg peaks as proposed by Bielfeldt, Yefanov, Mnich and Chapman (J. Appl. Cryst., 2026), which raise the number of constraints per unknown.

**Next steps, in order of value**

1. Derive the 0.36 × (1 − 1/ρ) relation for the typical wrong structure. It is the most tractable piece and would anchor the rest.
2. Characterise the low tail of the misfit distribution and the growth rate of the number of wrong minima, which together would give the margin curve.
3. Repeat the simulations with realistic atomic shapes, unequal atoms and symmetry, and with a verified exhaustive search at small sizes.
4. Run the blind test with established programs such as SHELXT and SIR in place of the solver used here, to separate the information limit from the solver limit.
5. Use the framework to predict the gain from extra measurements, starting with intensity gradients at Bragg peaks.

## Review and corrections

On 22 December 2026 the report and the code were reviewed by three AI reviewer agents (instances of Claude), one each for the numbers, the science and prior work, and the code. This is not peer review by crystallographers and does not replace it. Every table was found to regenerate from the raw output files. The review led to these changes.

- **A scaling error in the two benchmark tests.** Measured amplitudes were not corrected for their fall-off with resolution when a case had fewer than 160 reflections, which covers most cases at 2.5 and 2.0 Å. The true structure then fitted worse than it should. Both tests were re-run. In the symmetry test the changeover moved from 1.6 to 2.1 down to 1.2 to 1.6. In the molecule test the numbers solved changed from 29, 35, 27 and 2 to 35, 34, 29 and 5 at 2.0, 2.5, 3.0 and 4.0 Å, and the number of ambiguous cases rose from 27 to 34 (from 8 of 19 to 15 of 20 for ρ of 1.2 to 1.6), with the changeover in the same place and still none above 2.1. With built shapes the numbers solved changed from 32, 33 and 33 to 34, 29 and 33 at 2.0, 2.5 and 3.0 Å. The earlier outputs are kept in the repository under `benchmark/results/before_scaling_fix/`. The five-structure check and the blind test use a different scaling routine and are not affected.
- **A wrong figure in the summary.** The statement that symmetry moves the limit “from about 2 Å to about 2.5 Å” did not follow from the numbers and has been replaced.
- **Claims withdrawn or weakened.** That the same threshold appeared under three ways of counting. That ambiguity ends far below the level the 2018 paper requires. The agreement with the 2018 score is now described as following by construction. The exponential number of wrong minima is now labelled an assumption. Margins and thresholds are stated throughout as limited by the search.
- **Figures corrected.** The range of the gap in the blind test, the size dependence in the simulations, the spread of the real-data values around the curve, and the number of cases above ρ = 2.1 in the molecule test (162, not 185).
- **Prior work added** on constraint counting, on thresholds for random measurements, and on the origin of the 1.2 Å rule.
- **Code.** The scorer now tries origin shifts from atoms spread through a submission and not only the first twelve. Molecular unknowns are counted correctly for one- and two-atom fragments and for polar space groups. A requirements file, the lists of structures used in each test and a script to download the source files were added.

**Second review, 23 December 2026.** Three further reviewer agents checked the corrected report: one the numbers, one the science against the full texts of six prior papers, one the code. The tables and counts again reproduced from the raw files, the scaling repair was found correct, and the statements about the six papers were found accurate apart from points of emphasis, now corrected. The science reviewer still recommended major revision. Changes made: ρ is no longer called the same quantity as the constraint ratio of Millane and Arnal; the summary now says the threshold near 2 was not reproduced consistently; several statements were corrected (the gain in ρ from symmetry without a centre, what “no wrong structure found” means in 25 cases, the size of the change in the molecule test after the scaling repair); one table in the repository that had gone stale was regenerated.

The second review also found weaknesses that need new runs and are not fixed. They limit what the two benchmark tests show, and a reader should weigh those tests accordingly.

- **The changeover in the symmetry test is confounded.** The cases below ρ = 1.2 are almost all non-centrosymmetric structures at 2.5 Å (19 of 21), and those between 1.2 and 1.6 are mostly centrosymmetric structures at 2.5 Å (34 of 42). So the step between the two bins may be a difference between kinds of structure and not an effect of ρ. Eleven cases have ρ below 1, where ambiguity follows from counting alone. This test has since been re-run at 2.5 Å with 10 starts in place of 3 and with the shell of reflections from 2.5 to 2.0 Å held back and never fitted. With more starts a wrong structure fitted as well as the true one in 25 of 60 cases (21 before): 17 of 24 structures without a centre of symmetry and 8 of 36 with one. On the held-back reflections none of the 600 end points (599 wrong, one in between) fitted as well as the true structure: it had a median R of 0.18 there, and no wrong one was below 0.38. So here too the ties on the fitted data are over-fitting. The held-back shell is extra data, so this does not show that 2.5 Å data alone would have been enough, and the difference between the two kinds of structure remains.
- **The changeover in the molecule test rests on very few data.** The ambiguous cases have 5 to 22 reflections each, with a median of 11, and 12 of them have ρ of 1 or less.
- **Wrong answers in the molecule test may be impossible packings.** That search has no check for overlapping molecules. In four structures inspected at 4.0 Å, 7 of 16 wrong answers had atoms of different molecules closer than 1.4 Å. Some of the cases counted as ambiguous would not survive such a check. This one has since been tested. The 60 structures were re-run with 10 starts at 4.0 Å (58 usable cases, plus two low-data cases at 3.0 Å with 6 starts), rejecting any move that brings atoms of different molecules within 2.2 Å, and holding back the shell of reflections just beyond the cut (down to 3.2 Å), which was never fitted. With overlaps excluded, a wrong structure fitted as well as the true one in 16 of 16 cases below ρ = 1.2, in 9 of 20 between 1.2 and 1.6 (15 of 20 before), and in none of 15 between 1.6 and 2.1 (3 before). So the ambiguous cases fell from 34 to 25 and none is left above ρ = 1.6. On the held-back reflections not one of those 25 wrong structures fitted as well as the true one: the true structure had a median R of about 0.11 there and the best-fitting wrong structures a median of 0.63 (0.43 to 0.89). The ties are therefore over-fitting of about a dozen reflections, as the reviewer suspected. The held-back shell is extra data, so this does not show that 4 Å data alone would have been enough. With 10 starts the search solved 13 of 58 structures at 4.0 Å, against 6 with 4 starts. Hydrogens were still left out.
- **Hydrogen atoms are left out of the model.** In the one structure checked, the published positions fit at R = 0.12 without hydrogens and 0.05 with them. The low R of the true structure at low ρ is reached only by letting its atoms shift, within the 0.5 Å tolerance, to absorb this. Against the unrefined published positions a wrong structure fits at least as well in 21 of 21 cases below ρ = 1.2 and 37 of 39 between 1.2 and 1.6.
- **The counts at low ρ are noisy.** Repeating with other random seeds or another assumed thermal factor (2 or 8 Å² in place of 4) moves the count by about two cases in fifteen, and individual verdicts flip. The data themselves support a value of about 3 Å² (range 1 to 6).
- **The model error is not a constant 10%.** The fit of the true structure improves as data are removed (3% at the lowest ρ, 11% at the highest), partly because few data are easy to fit. When this was written no reflections had been held back on measured data; the later runs described below do that.
- **Finding no wrong structure shows little** when the same search finds the true structure in 3 of 180 cases. The counts of “none above” a threshold are weaker evidence than the counts below it.
- **Smaller points.** About one in seven of the bonds counted as free rotations is an amide or conjugated bond, so molecular unknowns are overcounted by about half a parameter per structure. The scale factor and thermal factor are not counted as unknowns. The simulated curve is for structures without a centre of symmetry, and is compared here with centrosymmetric ones.

What can be said after both reviews: wrong structures that fit the data they were fitted to as well as the true one were demonstrated for ρ near or below 1 to 1.5, at 2.5 to 4 Å. Above that, none was found, by searches too weak to make that conclusive. In both re-runs every such wrong structure failed badly on reflections just beyond the cut, which the true structure fitted. The runs that followed from this, with data held back inside the cut, are reported in the section “Cross-validation: do the data recognise the true structure?”.

**Third review, 23 December 2026.** Three more reviewer agents checked the version with the cross-validation results: the numbers, the whole document against the full text of Brünger (1993), and the code of the new runs. The headline figures reproduced. No leak of held-back reflections into the fitting was found, and a control with the measured amplitudes shuffled removed the true structure’s advantage, as it should. The statements about Brünger’s paper were found accurate. The reviewer of the whole document still said not to publish until four things were fixed: the claim that cross-validation “can pick” the structure went beyond the test; the section on uses still relied on the withdrawn thresholds; the credit to Brünger lacked references and counted random starts as new; and the AI authorship was not stated at the top. All four have been changed in the text. Seven loosely stated figures were corrected.

Found in the third review and not fixed, because they need new runs:

- **The true structure’s held-back score is flattering.** It is refined gently from positions that came from the full data. Given the same annealing the search uses, in three structures checked, it drifted (28% to 86% of atoms still right) and its held-back R rose from about 0.1 to 0.3 to 0.4, still below the 0.4 to 1.0 of wrong results in that check but much closer. A threshold for use in practice should be set from right answers that a search produced, as in the molecule test, not from this reference.
- **Wrong structures that fit all the data were never themselves cross-validated.** The 900 wrong results were new searches on each four-fifths.
- **The steered search does not test steering.** Its kept candidates were re-annealed each generation at a temperature that took even the exact true structure down to 19% to 44% of atoms right in 12 of 12 trials. The two versions also used different random seeds and unequal effort for parents and children. Its failure therefore said nothing about whether a held-back score can guide a search. This has since been repaired and re-run: kept candidates are now only refined at zero temperature, both versions start from the same population, and the reported score comes from a fifth of the data used neither for fitting nor for ranking in that generation. The result is in the Summary: none of 9 solved in either version, the true structure is retained when seeded under held-back ranking and lost under fit ranking, and the held-back version ends with wrong structures that score as well as the true one.
- **The overlap check has a fault.** For 6 of the 60 structures the molecule sits on a symmetry element, and the check counts the bond between its two halves as an overlap. The true packing is then unreachable for those six in the runs that used the check. This affected the numbers solved in those runs, not the held-back comparison. It has since been repaired (pairs bonded across the symmetry element are exempt) and the six structures re-run. Nothing material changed: still 13 of 58 solved at 4.0 Å, the same counts of ties, and the 3.0 Å figures moved by one to three counts.
- **Small held-back sets give false passes.** In the molecule test, most wrong results that passed a held-back threshold came from parts with 6 or fewer held-back reflections. Choosing among many candidates on a dozen reflections would let wrong ones through.

References cited in this section and not in the list at the end: Brünger, A. T. (1992). Free R value: a novel statistical quantity for assessing the accuracy of crystal structures. Nature 355, 472–474 (abstract only). Brünger, A. T. (1993). Assessment of phase accuracy by cross validation: the free R value. Methods and applications. Acta Cryst. D49, 24–36 (read in full). Luebben, J. and Gruene, T. (2015). Proc. Natl Acad. Sci. USA 112, 8999–9003 (not read). Burla, M. C., Carrozzini, B., Cascarano, G. L., Giacovazzo, C. and Polidori, G. (2017). Acta Cryst. A73 (abstract only). Scheres, S. H. W. and Gros, P. (2001, 2004). Acta Cryst. D (not read). Liu, Z.-C. and co-workers (2012) and Millane, R. P. and Lo, V. L. (2013), as cited by Millane and Arnal (not read).

Points raised in the first review and not yet addressed:

- There are no confidence intervals, and cases that come from the same structure at different resolutions are counted as if independent.
- In every test except one, ρ changes only through resolution, so the two cannot be told apart.
- “Wrong” is defined by phase error in the five-structure check and the blind test, and by misplaced atoms in the benchmark tests.
- The true structure and the wrong structures did not get equal search effort. The reviewer who checked this found the refinement of the true structure had converged, so it should not bias the comparison.
- The simulations and the blind test were not re-run.

## How this was done, and references

The computations, literature checks and drafting were carried out with Claude, an AI model made by Anthropic, at the author’s direction. The code is Python with NumPy; the benchmark also needs gemmi, and the built-shape test needs RDKit. Structures and measured intensities came from the Crystallography Open Database. The predictions for the blind test were saved to a file before the test was run.

**Scripts and raw outputs** (at https://github.com/pileofflapjacks1/low-resolution-phasing-benchmark, where some files have shorter names)

- Margin simulations: `ambiguity_margin.py`, `ambiguity_margin_hopping.py`, `ambiguity_margin_seeded.py`, `ambiguity_profile.py`, with matching result files
- Mechanism: `ambiguity_theory.py`, `ambiguity_minima_stats.py`, `ambiguity_tail.py`, `ambiguity_theory_results.txt`
- Real data: `uniqueness_check.py`, `ambiguity_real_data_results.txt`
- Blind test: `blind_test_predictions.txt`, `blind_test.py`, `blind_test_summary.txt`, and solver and annealing outputs

The benchmark, the symmetry test and the molecule search are in the `benchmark/` folder of the same repository, with their raw outputs in `benchmark/results/`.

**References**

- Al-Asadi, A., Chudin, E. and Tsodikov, O. V. (2012). Acta Cryst. A68, 313–318. Not read in full.
- Al-Asadi, A., Leggas, D. and Tsodikov, O. V. (2014). Ambiguity of structure determination from a minimum of diffraction intensities. Acta Cryst. A70, 354–357.
- Bielfeldt, S., Yefanov, O., Mnich, M. and Chapman, H. N. (2026). Iterative phase retrieval in macromolecular crystal diffraction using the gradients of intensities. J. Appl. Cryst.
- Cervellino, A. and Ciccariello, S. (2005). Acta Cryst. A61, 494–500. Read in part.
- Fischer, K. F., Kirfel, A. and Zimmermann, H. (2005). Structure determination without Fourier inversion. Part I. Z. Kristallogr. 220, 643–656.
- Leggas, D. and Tsodikov, O. V. (2015). Determination of small crystal structures from a minimum set of diffraction intensities by homotopy continuation. Acta Cryst. A71, 319–324.
- Patterson, A. L. (1944). Ambiguities in the X-ray analysis of crystal structures. Phys. Rev. 65, 195–201. Cited from the papers above.
- Shkel, I. A., Lee, H. S. and Tsodikov, O. V. (2011). Conditional ambiguity of one-dimensional crystal structures determined from a minimum of diffraction intensity data. Acta Cryst. A67, 292–296.
- van der Plas, J. L., de Graaff, R. A. G. and Schenk, H. (1998). Acta Cryst. A54, 262–266 and 267–272.

* Shankland, K. (2004). Global Rietveld refinement. J. Res. Natl. Inst. Stand. Technol. 109, 143–154. Read as a summary, for the resolution guideline only.

- Kabova, E. A., Cole, J. C., Korb, O., López-Ibáñez, M., Williams, A. C. and Shankland, K. (2017). Improved performance of crystal structure solution from powder diffraction data through parameter tuning of a simulated annealing algorithm. J. Appl. Cryst. 50, 1411–1420. Read as a summary.
- Oeffner, R. D., Afonine, P. V., Millán, C., Sammito, M., Usón, I., Read, R. J. and McCoy, A. J. (2018). On the application of the expected log-likelihood gain to decision making in molecular replacement. Acta Cryst. D74, 245–255.

Added after review. Elser and Millane, McCoy and co-workers, Millane and Arnal, Read and co-workers and Shankland and co-workers (2010) were read in full; the others were checked against their abstracts and bibliographic records only.

- Elser, V. and Millane, R. P. (2008). Reconstruction of an object from its symmetry-averaged diffraction pattern. Acta Cryst. A64, 273–279.
- Maillard, A., Loureiro, B., Krzakala, F. and Zdeborová, L. (2020). Phase retrieval in high dimensions: statistical and computational phase transitions. arXiv 2006.05228.
- Miao, J., Sayre, D. and Chapman, H. N. (1998). Phase retrieval from the magnitude of the Fourier transforms of nonperiodic objects. J. Opt. Soc. Am. A15, 1662–1669. Also: McCoy, A. J., Oeffner, R. D., Wrobel, A. G., Ojala, J. R. M., Tryggvason, K., Lohkamp, B. and Read, R. J. (2017). Ab initio solution of macromolecular crystal structures without direct methods. Proc. Natl Acad. Sci. USA 114, 3637–3641. And: Shankland, K., Markvardsen, A. J., Rowlatt, C., Shankland, N. and David, W. I. F. (2010). A benchmark method for global optimization problems in structure determination from powder diffraction data. J. Appl. Cryst. 43, 401–406.
- Millane, R. P. and Arnal, R. D. (2015). Uniqueness of the macromolecular crystallographic phase problem. Acta Cryst. A71, 592–598.
- Morris, R. J. and Bricogne, G. (2003). Sheldrick’s 1.2 Å rule and beyond. Acta Cryst. D59, 615–617.
- Read, R. J., Oeffner, R. D. and McCoy, A. J. (2020). Measuring and using information gained by observing diffraction data. Acta Cryst. D76, 238–247.
- Sheldrick, G. M. (1990). Phase annealing in SHELX-90: direct methods for larger structures. Acta Cryst. A46, 467–473.
- Wilson, A. J. C. (1950). Largest likely values for the reliability index. Acta Cryst. 3, 397–398.
- Zhao, J. and co-workers (2025). XDXD: end-to-end crystal structure determination with low resolution X-ray diffraction. arXiv 2510.17936.

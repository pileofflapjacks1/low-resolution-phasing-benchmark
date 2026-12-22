# How much data does a crystal structure need? A margin law for phasing from intensities alone

Dec 21, 2026

## Summary

X-ray diffraction records the intensity of each reflection from a crystal but loses its phase. For small molecules at high resolution the atomic structure can still be recovered from intensities alone. As resolution drops this stops working. This study asks a simple question about that boundary: **how many measured reflections per unknown atomic coordinate does it take before the data single out the right structure?**

The approach is to measure, for a given amount of data, how well the best *wrong* structure can fit. That misfit is the safety margin protecting the right answer. If the margin is smaller than the experimental and model error, the data cannot tell right from wrong.

The main findings:

- **A margin law.** For structures that are wrong in most of their atoms, the best achievable fit depends on the number of reflections per coordinate, written ρ, and hardly at all on the size of the structure. Between ρ = 1.5 and 4 it follows roughly 0.54 × exp(−3.57 / ρ). This comes from simulations of 8 to 20 atoms.
- **A mechanism.** The average misfit of wrong structures depends only on ρ, their spread shrinks as the data grow, and their number grows exponentially with size. These effects cancel, which is why size drops out.
- **A practical threshold.** With the roughly 10% error of a simple atomic model, the law puts the limit near ρ = 2. For typical organic crystals that is about 1.7 Å.
- **A blind test on 55 new structures.** Predictions were written down before any run. The rule held as a floor: below ρ = 1.6 the solver succeeded in 2% of cases. It did not hold as a guarantee: above ρ = 3 the solver succeeded in 47%, short of the predicted majority. One prediction, that wrong structures would usually fit as well as the true one at low ρ, was not confirmed.

This is an empirical law with a partial explanation. It is not a theorem, and it does not solve the phase problem. It is a quantitative statement about when the problem is solvable from intensities alone, which the earlier literature flagged as unstudied.

## Background

A crystal with N atoms in its repeating unit has 3N − 3 unknown coordinates once the arbitrary origin is fixed. A diffraction experiment to a resolution limit d yields M independent intensities. Their ratio,

ρ = M / (3N − 3),

is the number of measurements per unknown. Because M grows as the inverse cube of d, ρ rises quickly as resolution improves. For a typical organic crystal ρ is about 1.4 at 2.0 Å, 2.4 at 1.7 Å, 3.5 at 1.5 Å and 5.5 at 1.3 Å.

A counting argument says the problem needs ρ of at least 1. In practice the requirement is higher, because intensities carry measurement error and because any atomic model is an approximation. The practical rule of thumb in the field is that direct methods need data to about 1.2 Å. This study tries to replace the rule of thumb with a measured relation.

## Prior work and what it leaves open

The question of how many structures share the same intensities goes back to Patterson, who named such structures homometric. Four papers bear directly on this study. All four were read in full.

| Paper | What it establishes | What it leaves open |
| --- | --- | --- |
| Shkel, Lee and Tsodikov, Acta Cryst. A67, 292 (2011) | Exact algebra for a one-dimensional crystal with fewer than five atoms and the minimum number of intensities. At most two structures for four atoms. | States that studies of stability under experimental error “are yet to be carried out.” |
| Al-Asadi, Leggas and Tsodikov, Acta Cryst. A70, 354 (2014) | Counts algebraic solutions at exactly the minimum of data, ρ = 1, using Bernstein’s theorem. The count grows at least exponentially with size. | No error, no data beyond the minimum, complex rather than physical solutions. |
| Leggas and Tsodikov, Acta Cryst. A71, 319 (2015) | Computes all solutions in three dimensions for two to four atoms. Physical solutions are far fewer than the bound, and one extra exact intensity removes the ambiguity. | No proof, no error, nothing beyond four atoms. |
| Fischer, Kirfel and Zimmermann, Z. Kristallogr. 220, 643 (2005) | Introduces quasi-homometric structures: different structures that cannot be told apart within experimental error. One-dimensional examples with two and three atoms. | No relation between ambiguity and amount of data. Says a systematic study “is still pending.” |

So the count of exact solutions at the minimum is known, and the idea of error-induced ambiguity has a name. What was not found in these papers, or in a wider search, is a measurement of how the margin against wrong structures grows with data, for structures of realistic size in three dimensions. That is the gap this study addresses. The search was not exhaustive, and later papers in the Fischer series were read only as abstracts.

## Method

**Model.** N equal point atoms at random positions in a triclinic cell with no symmetry. The data are the M lowest-resolution intensities, computed without error.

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

Across a 2.5-fold range of size the margin at fixed ρ changes by about a tenth. The slight rise with size is probably the search becoming less effective for larger structures. The formula in the last column is a two-parameter fit made after seeing the data. It describes ρ from 1.5 to 4 and overestimates the margin at 1.2, where the margin must fall to zero as ρ approaches 1.

### Nearly right structures: the margin shrinks with size

When the search is seeded at the true structure, the closest competitor at high ρ is the true structure with a single atom misplaced. Its margin follows about 0.47 / √N at ρ of 3 to 4: 16.2%, 14.1%, 12.6% and 10.5% for 8, 12, 16 and 20 atoms at ρ = 4. This is expected, since one misplaced atom changes each amplitude by an amount of order 1/√N relative to its size. Such competitors give nearly correct phases and are repaired by ordinary refinement, so they do not limit structure solution.

### The crossover

Globally wrong structures fit as well as nearly right ones only at ρ of about 1.2 to 1.5. Above that, the closest competitors are near the truth. Below it, the data no longer point toward the answer.

### Effect of search effort

For 8 atoms, raising the number of random trials from 100 to 10,000 lowered the best globally wrong fit from 17.2% to 14.1% at ρ = 3 and from 10.6% to 8.7% at ρ = 2, after which it stopped falling. The tables above may therefore be high by 15 to 20% in relative terms.

## Why the law does not depend on size

Three measured facts combine into an explanation.

1. **The typical wrong structure.** When a search stalls in a wrong local minimum, the average misfit depends only on ρ. It follows about 0.36 × (1 − 1/ρ): measured 6, 11, 17.5, 22, 25.5 and 29% at ρ = 1.2, 1.5, 2, 2.5, 3 and 4, against 6, 12, 18, 22, 24 and 27% from the formula. The same values appear for 8, 12, 16 and 20 atoms. The factor (1 − 1/ρ) is the fraction of measurements left over after the coordinates have absorbed what they can.
2. **The spread.** For one target structure, the spread of misfits among wrong minima shrinks as one over the square root of the number of reflections. The product of spread and √M was 0.26, 0.29 and 0.30 for 8, 12 and 16 atoms at ρ = 3.
3. **The number of wrong minima** grows exponentially with the number of atoms.

The best wrong structure is the lowest draw from a distribution with fixed mean, a width proportional to 1/√N, and a number of draws exponential in N. For a bell-shaped distribution the lowest of e^(sN) draws lies √(2sN) widths below the mean. The √N cancels, leaving a quantity that depends only on ρ. This is the structure of the random energy model from statistical physics.

The explanation is qualitative. The low tail of the measured distribution is thinner than a bell curve, so the argument does not yet yield the margin values. A second approach, balancing the probability that a random structure fits against the number of candidate structures, gives the right shape and magnitude only if the assumed number of candidates per atom varies with ρ, so it predicts nothing on its own. Deriving the law remains open.

## Real data: five structures

The first check used measured intensities for five triclinic organic crystals from the Crystallography Open Database, each with about 20 non-hydrogen atoms in the cell. For each resolution, the published structure was refined as point atoms against the measured data, and wrong structures were sought by simulated annealing.

| Resolution | ρ | True structure misfit | Best wrong structure misfit | Law |
| --- | --- | --- | --- | --- |
| 2.0 Å | 1.3 to 1.6 | 5 to 11% | 5 to 11% | 4 to 6% |
| 1.7 Å | 2.2 to 2.7 | 6 to 12% | 12 to 21% | 11 to 14% |
| 1.5 Å | 3.3 to 3.9 | 9 to 12% | 22 to 27% | 18 to 22% |
| 1.3 Å | 5.1 to 6.1 | 12 to 15% | 21 to 34% | 27 to 30% |

The true structure misfits by about 10% at every resolution, because real atoms are not points. Wrong structures follow the shape of the law, running 20 to 40% higher, as expected from a light search and from model error. The gap between right and wrong opens near ρ = 2, where the law crosses 10%. At 2.0 Å wrong structures fit better than the truth for two of the five crystals.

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

## What failed, and limits

**The rule is a floor, not a guarantee.** Success rises steadily with ρ and is essentially absent below 1.6. But above the threshold the solver still fails in more than half the cases on these 22 to 38 atom structures. There the solver is the limit, not the information in the data.

**An earlier claim did not generalise.** On two 20-atom crystals at 2.0 Å, wrong structures fit the measured data better than the true one. On the 55 larger structures the true structure was usually still the best fit at low ρ. The gap was small, 0 to 4 percentage points of R, and it narrowed as the search was strengthened, which is what the law predicts for ρ near 1.4. A thin margin is not an absent one. A stronger solver, or one with prior knowledge of chemistry, could in principle still succeed at 2 Å. Recent machine-learning methods claim exactly that.

**Margins are upper bounds.** No search used here is exhaustive. More effort lowered the margins by 15 to 20%.

**The fitted formula is descriptive.** It has two parameters fitted to five points after the fact, and it is wrong near ρ = 1.

**No theorem.** The mechanism explains size independence in outline. Neither the 0.36 × (1 − 1/ρ) law for typical wrong structures nor the margin law has been derived.

**Narrow scope.** Simulations used equal point atoms at random positions with no symmetry and no error. Real-data tests used small triclinic organic crystals. Heavy atoms, higher symmetry, proteins and solvent were not tested. Two crystals with a sulfur or bromine atom in the first set were easier than the law suggests.

**Other directions tried and dropped.** Earlier in the project, three attempts to push the solver to lower resolution with chemical knowledge failed: a bond-geometry constraint inside the iteration, imposing the inversion symmetry, and treating protein residues as single scatterers on calculated data for crambin.

## What this is useful for, and next steps

**A yardstick for low-resolution claims.** Given a crystal’s atom count and resolution, ρ is known before any phasing is attempted. The margin law then says how accurate the data and model must be for the intensities alone to identify the structure. When a method reports success at a ρ where the margin is a few percent, most of the answer must be coming from prior knowledge and not from the data. That is a useful thing to be able to say about machine-learning phasing, where the balance between data and learned prior is not currently measured.

**Planning experiments.** The same number indicates how much additional data a given crystal needs, whether from higher resolution, from several crystal forms, or from measurements between the Bragg peaks as proposed by Bielfeldt, Yefanov, Mnich and Chapman (J. Appl. Cryst., 2026), which raise the number of constraints per unknown.

**Next steps, in order of value**

1. Derive the 0.36 × (1 − 1/ρ) law for the typical wrong structure. It is the most tractable piece and would anchor the rest.
2. Characterise the low tail of the misfit distribution and the growth rate of the number of wrong minima, which together would give the margin law.
3. Repeat the simulations with realistic atomic shapes, unequal atoms and symmetry, and with a verified exhaustive search at small sizes.
4. Run the blind test with established programs such as SHELXT and SIR in place of the solver used here, to separate the information limit from the solver limit.
5. Use the framework to predict the gain from extra measurements, starting with intensity gradients at Bragg peaks.

## How this was done, and references

The computations, literature checks and drafting were carried out with Claude, an AI model made by Anthropic, at the author’s direction. All code is plain Python with NumPy. Structures and measured intensities came from the Crystallography Open Database. The predictions for the blind test were saved to a file before the test was run.

**Scripts and raw outputs** (in this repository, where some files have shorter names)

- Margin simulations: `ambiguity_margin.py`, `ambiguity_margin_hopping.py`, `ambiguity_margin_seeded.py`, `ambiguity_profile.py`, with matching result files
- Mechanism: `ambiguity_theory.py`, `ambiguity_minima_stats.py`, `ambiguity_tail.py`, `ambiguity_theory_results.txt`
- Real data: `uniqueness_check.py`, `ambiguity_real_data_results.txt`
- Blind test: `blind_test_predictions.txt`, `blind_test.py`, `blind_test_summary.txt`, and solver and annealing outputs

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

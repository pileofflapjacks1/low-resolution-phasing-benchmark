# Phasing lysozyme from several crystal forms: what works on measured data, and what is missing

Dec 24, 2026 · Joe

> **Work in progress: this report needs further review.** The computations, literature check and writing were done by Claude, an AI
> model, at the author's direction. One AI agent has reviewed it, and its corrections are included. No crystallographer has checked it and it is not peer reviewed.
> Please do not rely on it without checking it yourself. Corrections are welcome.

## Summary

X-ray diffraction gives the strengths of the reflections but not their phases. If the same molecule crystallises in several
different ways, each crystal samples the same molecule differently, and together they may hold enough information to recover
the phases. This idea is about sixty years old. We tested it on measured data from hen egg-white lysozyme.

- **Works, with the molecule's placement given.** We gave the search the outline of the molecule and its exact orientation and
  position in each of six crystals. All phases started random. No atoms were used in the search, and no crystal has internal symmetry to help. The
  lowest-misfit run had a phase error of 31° and 32° in two batches of 32 (random is about 90°), at 3.0 Å. Three crystal forms
  were enough in the one order tried; two were not.
- **The sign is not settled.** A density and its negative fit the data equally well. Our rule for choosing between them was right in only
  about six runs in ten. "Works" above means: up to that one yes-or-no choice.
- **Orientations can be found from the intensities.** The relative rotations of the crystals came out with a mean error of 1.9°
  for six forms (marginal under our own rule) and 1.3° for nine.
- **Positions were not found, so this is not a method for solving an unknown structure.** Our searches for where the molecule sits in each crystal failed even on
  simulated data with the outline's facing given. By the rule written beforehand we stopped, and never tried that step on measured data.
- **Everything is one protein.** Hen lysozyme only, with an outline made from its known structure.

Early work on haemoglobin fixed signs in centric zones from measured shrinkage stages (Bragg and Perutz 1952; Perutz 1954). Apart from that, we
found no earlier report of general three-dimensional phases recovered from random starts on measured data from several crystal forms,
without internal symmetry, even with outline and placement given as here. Our search was not exhaustive and we do not claim to be first. The idea itself is not ours.

## Background and earlier work

- Bragg and Perutz (1952) used haemoglobin crystals at different stages of shrinkage to follow the molecule's transform between
  lattice points and fix signs in centric zones; Perutz (1954) took this further. That was measured data from what are, in effect, several crystal forms.
- Rossmann and Blow (1962, 1963) proposed that copies of one molecule, within a crystal or in different crystals, could supply phases,
  after finding their relative rotations and then their positions. Main and Rossmann (1966) wrote the equations. The three steps
  of this report are that same programme. (We did not read these papers from the 1950s and 1960s in full, and rely on Metz et al. and Lebedev's 2009 thesis for their content.)
- Averaging density over crystal forms is a standard way to *improve* phases that already exist (Kleywegt and Read, 1997).
- Yoshimura et al. (2016) come closest on measured data. They phased a viral domain from three crystal forms, starting from a featureless
  envelope cut out of a poor map of the whole virus and placed in each crystal by molecular replacement, a step this report did not achieve. Starting phases came
  from that envelope and were not random. With one matrix per molecule (4 copies in three crystals, one of which holds two) it failed, phase difference 81.8°. Adding
  the threefold symmetry inside each crystal (12 copies) made it work, 57.4°.
- Metz et al. (2021) phased simulated data from several crystal forms by an iterative projection algorithm, with the envelope and
  positions known. One of their two examples was two lysozyme forms, including 193l, to 2 Å. They argued that three forms should be enough without an
  envelope and two with one, and left measured data as future work. Step 1 here is close to their test, on measured data at 3 Å with more forms.
- Lo, Kingston and Millane (2016) determined virus phases with no initial phases, from fivefold internal symmetry and a spherical shell.
  He, Jiang and Su (2019) used internal symmetry in a similar way. Kingston and Millane (2022) phased
  single crystal forms with high solvent content; Barnett, Millane and Kingston (2024) analyse how such searches behave.

**How we searched.** Web searches, OpenAlex and Europe PMC (full-text search where available), the papers listed as citing Metz et al. and
Yoshimura et al., and two reviews of density averaging (Rossmann 1990; Kleywegt and Read 1997). One search result could not be opened.
Older and paywalled work is the likeliest gap. If you know of an earlier case, please open an issue.

## Data

All forms have one molecule in the asymmetric unit. Data and coordinates are from the Protein Data Bank.

| Entry | Space group | Solvent | Used in |
|---|---|---|---|
| 193l | P4₃2₁2 | 39% | all steps |
| 8dz7 | P2₁2₁2₁ | 44% | all steps |
| 1aki | P2₁2₁2₁, different cell | 43% | all steps |
| 2fbb | P6₁22 | 51% | all steps |
| 1ps5 | C2 | 38% | all steps |
| 4lzt | P1 | 32% | all steps |
| 7p6m, 2pc2, 2d4j | P1, C2, P2₁ | 20–37% | added for positions |

The solvent figures are those recorded in the entries, and are too low for methods that rely on large solvent regions.

## Step 1: phases, with outline and placement given

**Method.** The search alternates between two demands, using the relaxed-reflect-reflect scheme (see Elser, Lan and Bendory 2018):
the amplitudes must equal the data, and one common density inside the outline, with flat solvent outside, must explain all forms.
The second is an exact linear projection, with no interpolation. There are 15,175 reflections and 5,297 free
density parameters. Settings were chosen on simulated data and then frozen. The answer is the run
with the lowest amplitude misfit, chosen without looking at phases. The pass mark, below 60°, was written down first.

**Taken from the known structures:** the outline (193l blurred to 10 Å), the exact placements, and a seven-number scale for each data set (overall scale and
direction-dependent fall-off), fitted to that form's own model.
The outline carries real shape information.

Phase error is the amplitude-weighted mean difference from the phases of the deposited models.

| Data | Lowest-misfit run | Runs below 60° | Runs above 120° (negative map) |
|---|---|---|---|
| Measured, six forms, seed 3 | 31° | 11 of 32 | 11 |
| Measured, six forms, seed 11 | 32° | 20 of 32 | 7 |
| Measured, scrambled within resolution shells | 92° | 0 of 32 | 0 |
| Measured, one form alone (193l) | 89° | 0 of 32 | 0 |

For seed 11 the error is about 20° beyond 4 Å, 26° at 4–3.5 Å and 53° at 3.5–3.0 Å. The map's correlation with the
model-phased map is 0.84. No model was built into it.

The outline does not carry this result: filled with uniform density at the true placements, with no search, it gives 90° overall and 79° beyond 8 Å.
(This check was suggested by the reviewing agent.)

### Two controls added while writing this report

The plan was written before running them (`PLAN_controls.md`).

**Scales from the data alone.** Matching resolution shells between forms replaced the fit to known structures. The lowest-misfit run came out
at 149°, the negative of a map with about 31° error. The next two, almost tied, were 32° and 30°. So the scales do not need the known
structures, but **by our own rule this control failed, because the sign came out wrong.** With the step 2 rotations and a rough outline as well, and the true
positions and facing of the outline, the error was 52° (sign and free origin shifts taken out).

**How many forms.** Forms were added in one fixed order, model-based scales, 32 starts each.

| Forms | Reflections per free parameter | Lowest-misfit run | Best of 32, judged by true phases, sign taken out | Right / negative / neither |
|---|---|---|---|---|
| 193l, 8dz7 | 0.99 | 89° | 84° | 0 / 0 / 32 |
| + 1aki | 1.49 | 141° (negative of 39°) | 39° | 21 / 10 / 1 |
| + 2fbb | 2.09 | 37° | 37° | 21 / 11 / 0 |
| + 1ps5 | 2.52 | 149° (negative of 31°) | 31° | 16 / 14 / 2 |
| + 4lzt (main test) | 2.86 | 31° | 31° | 11 / 11 / 10 |

One order only, so this does not show that any three forms would do. Two forms gave fewer reflections than free parameters at 3 Å, so that failure does not contradict Metz et al.

### The sign

Amplitudes and our density constraint are both unchanged when the density is replaced by its negative. The first rule, positive mean density,
failed on simulated data. It was replaced before any measured run by positive skewness. Over all six measured runs with three or more forms, the
skewness rule was right in 105 of the 171 starts that reached a map or its negative, 61%, barely better than a coin. In three of the six the lowest-misfit answer was the
negative. That the two main batches both came out positive owed something to luck. A person comparing the two maps, or a better rule, may well settle it; we did not test that.

## How exact must the placement be?

Measured data, six forms, with scales from the known structures. "Error" is per form, in a random direction. Sign and free origin shifts
(4lzt and 1ps5) are taken out by comparison with the true phases, so a random answer scores about 88°.

| Outline | Placement error | Phase error |
|---|---|---|
| 20 Å blur, 20% too large | none | 37° |
| ellipsoid of the right proportions | none | 34° |
| 20 Å blur, 20% too large | 0.5°, 0.25 Å | 47° |
| same | 1°, 0.5 Å | 44° at 4 Å, after correcting positions from coarse to fine (one draw) |
| same | 2°, 1 Å | 87° and 75° at 4 Å, same procedure (two draws) |
| same | 5°, 2 Å (our decision case) | 88–89°: 0 of 3 draws by each of two versions (one draw of the second got only to 4 Å). A third version, one draw: 87° at 5 Å |

So a rough outline is enough, but in the few draws tried placement had to be right to about 1° and 0.5 Å. By the rule written beforehand this step failed. The right arrangement still fitted better than the
wrong ones found, which points to a failure of the search and not necessarily of the data.

## Step 2: rotations from intensities alone

Each pair of crystals was compared by a rotation function on their Patterson maps, a standard tool, and all pairs were solved jointly.
Compared with superposed models:

- At 2.5 and 3.0 Å, all six settings found the right arrangement, with mean pair errors of 1.1° to 2.0°. At 4.0 Å all three failed.
- The setting picked by our rule gave 1.9° (worst pair 3.8°). The pass mark was 1.5°, so this was marginal.
- Scrambled intensities gave a wrong answer.
- With nine forms the mean was 1.3° and the worst 3.0°.
- With these rotations, a rough outline, model-based scales, and the true positions and facing, phasing gave 44°.

The comparison is itself loose, because lysozyme's two domains move between crystals: superposing on one domain alone turns the forms by 2.0° to 4.2°,
on the other by 0.5° to 2.4°.

## Step 3: positions, not solved

Everything here is on **simulated** amplitudes, apart from the rotations, which came from measured data.

- Requiring that molecules do not overlap leaves 6% to 66% of positions, depending on the form. It does not reveal which way the outline faces.
- The fit shows that positions are right only when about four high-symmetry forms are right together. At 8 Å, four right gave a misfit of 0.207 against 0.238 for wrong sets;
  with one of the four wrong it was 0.231.
- Trying every combination would mean about 10⁸ sets for each of about 200 facings.
- Two searches that solve for positions and phases together found the answer in 0 of 12 and 0 of 24 runs, with the facing given. In the second, 20 of the 24 runs were
  even given two to six of the six positions at the start. It drifted away from the full right answer in all 4 runs that began there, so its settings may be poor.
- Improving one crystal at a time, from three or fewer right positions out of six, never reached more than three (15 runs). From four or five right it reached five or six in 6 of 15.

By the rule written beforehand, step 3 failed there and the measured data were not used for it.

## What is missing

1. A way to find three or four positions at once, or some signal that shows one right position on its own.
2. A reliable choice between a map and its negative.
3. A test on a second protein, with the outline from an independent source.

These are failures of our searches, not proof that the information is absent.

## Limits

- One protein, with unusually many good crystals. All plans, code and review are by one AI model.
- Lysozyme served for both development and testing. The plans were written before the runs, but were amended several times, as recorded in the `PLAN` files.
  They have no independent timestamp: everything here was first put in this repository at the end.
- The first test's plan called for 32 starts per data set. Some simulated sets got 8 or 16.
- The pass mark of 60° and the "realistic" placement errors are our judgement.
- Phase error is measured against deposited models, not against experimental phases.
- Some figures come from working notes, because the output was printed and not saved: the early simulated runs in `RESULTS.md`, the share of positions left by packing,
  the size of the full position search, the domain comparison, and the failure of the first sign rule. `results/README.md` lists what was repeated from a clean copy.

## References

- Barnett, M. J., Millane, R. P. & Kingston, R. L. (2024). *Acta Cryst.* D80, 800–818.
- Bragg, L. & Perutz, M. F. (1952). *Proc. R. Soc. Lond. A* 213, 425–435.
- Elser, V., Lan, T.-Y. & Bendory, T. (2018). *SIAM J. Imaging Sci.* 11, 2429–2455.
- He, H., Jiang, M. & Su, W.-P. (2019). *Crystals* 9, 55.
- Kingston, R. L. & Millane, R. P. (2022). *IUCrJ* 9, 648–665.
- Kleywegt, G. J. & Read, R. J. (1997). *Structure* 5, 1557–1569.
- Lebedev, A. A. (2009). PhD thesis, University of York.
- Lo, V. L., Kingston, R. L. & Millane, R. P. (2016). *J. Struct. Biol.* 196, 407–413.
- Main, P. & Rossmann, M. G. (1966). *Acta Cryst.* 21, 67–72.
- Metz, M., Arnal, R. D., Brehm, W., Chapman, H. N., Morgan, A. J. & Millane, R. P. (2021). *Acta Cryst.* A77, 19–35.
- Perutz, M. F. (1954). *Proc. R. Soc. Lond. A* 225, 264–286.
- Rossmann, M. G. (1990). *Acta Cryst.* A46, 73–82.
- Rossmann, M. G. & Blow, D. M. (1962). *Acta Cryst.* 15, 24–31.
- Rossmann, M. G. & Blow, D. M. (1963). *Acta Cryst.* 16, 39–45.
- Yoshimura, M. et al. (2016). *Acta Cryst.* D72, 830–840.

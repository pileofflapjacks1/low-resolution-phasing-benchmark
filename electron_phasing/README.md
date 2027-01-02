# Phasing proteins from electron multiple scattering: tests on three proteins

> **Preliminary.** Reviewed only by AI agents. No crystallographer has checked it, and it has not been peer reviewed.

The write-up is a separate document: https://claude.ai/artifact/A2VHiKEYHEfXMUAS5qothn (it opens once the author has made it public).
This folder holds the plans, code and logs behind it. The computations and writing were done by Claude, an AI model, at the author's direction.

**The method is not ours.** It comes from Hopkins, Low-Beer, Vasireddy, Spoth and Martynowycz, *Experimental Phasing by Dynamical Electron
Diffraction*, bioRxiv, December 2026, https://doi.org/10.64898/2026.12.21.775898 (not peer reviewed). Their code is
[SSpence](https://github.com/Martynowycz-Lab/SSpence) (MIT); some scripts here import it, and it is not copied here.

## Results in brief

| Test | Outcome |
|---|---|
| Crambin, two halves of 20 crystals (first planned test) | Failed |
| Crambin, two separate image sets, each solved from random phases | Maps agree at 0.78 (scrambled 0.07) |
| Proteinase K, collection B | Solved at 3.0 Å, after the search was retuned using the known phases |
| Proteinase K, collection B, second half alone (not blind) | Not solved at first. Solved later with a corrected score (`later-searches/corrected-score/`) |
| Proteinase K, collection B, two halves solved separately (not blind, second attempt) | Maps agree at 0.82; 0.75 and 0.78 without a crystal found in both halves (`later-searches/halves/`) |
| Proteinase K, collection A | Not solved at first. Solved later with thousands of starts (`later-searches/`) |
| Lysozyme, second image set (not blind) | Solved with the preprint authors' weights (`later-searches/`) |
| Papain | Too little signal. A later search with the corrected score did not solve it (`later-searches/`) |
| Lysozyme, blind test, two attempts | Not solved |
| Granulin, second blind test | Not solved, no claim made (`later-searches/granulin-blind-test/`) |
| Rough model plus the signal, against standard refinement | Better on crambin and proteinase K; failed its rules on lysozyme |

## Contents

| Path | What |
|---|---|
| `PLAN.md`, `RESULTS.md`, `code/` | Crambin: rules written before each test, every change, results, scripts |
| `fewer/` | Why fewer crystals fail |
| `model-start/`, `vs-refinement/` | Crambin from rough models, and the comparison with Servalcat |
| `next-protein/` | Simulations used to choose the next protein |
| `proteinase-k/` | Second protein. `hh1.log`, `hh2.log`, `sqC*.log` and `sq7*.log` are search logs |
| `blind-test/` | Lysozyme. `FROZEN.md` and `SHA256.txt` fix the settings and code before the download; `run/` is what was run |
| `lysozyme-model/` | Lysozyme from a predicted model (not blind) |
| `full-scattering/` | 60-beam calculation with known phases, and the corrected signal strengths |
| `results/` | Phases of the two crambin solutions as CSV, and logs |
| `review/` | Two checks run by the reviewing agents |
| `later-searches/` | Work added from 31 December 2026: more starts, the authors' weights, a second lysozyme set, papain, a corrected score, the granulin blind test, the two halves of collection B |

The plans are working notes, kept as written, with dated corrections at the end. **Where they differ from the write-up, the write-up is right.**
Two known cases: "all cases at 34 or below failed" was withdrawn, and the proteinase K density gain is 0.299, just under its 0.3 rule.

## Running

This is research code: dense, lightly commented, and not a package. Paths such as `/home/user/ed` are those of the machine it ran on and
must be changed. It needs Python 3 with NumPy, SciPy, numba and gemmi, a C compiler for `sweep.c`, DIALS to process images, and Servalcat
for the refinement comparison. Large intermediate files are not included, so the logs can be read but not regenerated without reprocessing.

## Images

Nothing here was measured by us. All images are public on Zenodo (CC BY 4.0):

- Crambin: [15858191](https://zenodo.org/records/15858191), [15849324](https://zenodo.org/records/15849324). Low-Beer, Vasireddy, Martynowycz, Spoth, Acehan, Crawley.
- Proteinase K, collection A: [20086111](https://zenodo.org/records/20086111). Chen and others.
- Proteinase K, collection B: [4121986](https://zenodo.org/records/4121986), [4121978](https://zenodo.org/records/4121978), [4121942](https://zenodo.org/records/4121942), [4282541](https://zenodo.org/records/4282541). Beale and others.
- Lysozyme: [6037632](https://zenodo.org/records/6037632). Xu, Bengtsson.
- Lysozyme, second set: [15527919](https://zenodo.org/records/15527919). Vlahakis, Flowers, Rodriguez.
- Granulin: [4327580](https://zenodo.org/records/4327580). Waterman, Buijsse, Kotecha, Yu.
- Papain: [14876608](https://zenodo.org/records/14876608).

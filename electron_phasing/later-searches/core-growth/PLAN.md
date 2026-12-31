# Growing from small groups of reflections: plan and stop rule
Written 2026-12-29 (Pacific), before any run. No download. Lysozyme and papain stay untouched until the last step.

## Target
Proteinase K A with 3,000 families, 1,024 reflections. The right answer scores far above every false one, but 0 of 1,792 starts (and 128 slow ones today) reached it. So a failure here is a failure of the search, not of the data.

## The idea
Pick a small, densely linked group ("core") of reflections. Search it thoroughly, keep MANY candidate answers, not just the best. Extend each candidate shell by shell, and drop candidates whose score on the newly added links falls behind (those links were not used to choose the candidate, so they are an independent check).

## How this differs from what already failed
| Earlier attempt | Why it failed | Difference here |
|---|---|---|
| Tensor, spectral and message passing (tensor-search) | They need each single term to agree about 5 times better than ours do; they start from averages over all terms at once | No averages or eigenvectors. Discrete candidates, each tested by the exact score. The hope rests on small groups having few enough states to visit all good ones |
| Long runs near the melting point, 16,000 sweeps, 1,024 reflections (fewer) | The whole set must fall into place at once | Only the core must fall into place by chance |
| Copies pulled together (fewer) | Copies agreed on wrong answers | Candidates stay independent and compete on fresh links |
Known from crambin (20 crystals): the right phases of the best 256 reflections were enough to finish; 128 were not. So the core search must deliver roughly right phases for a few hundred reflections.
The same theory that explains the tensor failure predicts trouble here too: a small core has less signal per reflection. Hence gate 1.

## Gate 1: can it work at all? (known phases, diagnosis only)
For cores of 32 to 512 reflections on proteinase K A measure:
(a) the smallest core whose right phases grow to the full answer in at least 8 of 32 copies;
(b) the largest core for which a search of at most 10 minutes finds a right-like answer (correlation at least 0.5 within the core) among the best 1,000 candidates, and more often than on scrambled data.
**GO only if (b) reaches (a), or if growing from the candidates of (b) works in steps. Otherwise STOP.** At most two ways of choosing cores.

## Gate 2: solve the target
PASS = the top-scoring answer at 1,024 reflections, picked without the known structure, has map correlation at least 0.5, in two separate seeds; the scrambled run does not; and the ordinary search with the same machine time does not. At most 6 settings, all listed.

## Gate 3: does it carry over? (settings frozen)
Crambin subsets t_24_1, t_24_2, t_20_2 (never solved, right answer ahead by about 3%). PASS = at least one solved, its scrambled run not.

## Then lysozyme, once
Four Apollo crystals, 1,024 reflections. Candidates ranked by score plus map contrast (stage 1 of shape-prior, frozen). Solved = top answer at least 0.5. Reported either way.

# Log
**Gate 1** (known phases): right cores of 192 grow to the full answer (18/32 with the old way of choosing cores, 32/32 with the second way: greedy growth from the strongest links, by link strength only). But 76,800 searches of a 192 core give 1 right-like candidate, at rank 48,816; at 128, 3, best rank 8,288. So single cores do not stand out: route (b) reaching (a) FAILS. The other route, growing candidates in steps, was then tried and works, see below. GO.
**Gate 2, settings tried:** (1) 51,200 starts on a 64 core, best 8,192 kept, 1.3x shells, two copies of each kept candidate, pruned by score on the new links; (2) same, pruned by total score; both reached 0.82 at 865 reflections before my 280 s time limit stopped them. (3) = (2) with only 256 kept beyond 600 reflections, for speed. (3) is FROZEN.
Seed 2: top answer 0.83 at 1,024 reflections, phase error 22 deg, 141 s. Scrambled, seed 1: 0.04.
Seed 3: 0.83. Seeds 2 and 3 agree with each other at 0.93. Scrambled, seeds 1 and 2: 0.04, 0.06. **GATE 2 PASSED** (seeds 2 and 3, frozen settings; the ordinary search on the same weights had 0 of 1,280 starts, several times the machine time).
**Gate 3, frozen settings:** t_24_1 0.05, t_24_2 0.10, t_20_2 0.14. **FAILED.** Scrambled crambin runs not made, as nothing was solved. Lysozyme therefore not run.
Extra, after the gates, one run each: collection A with the original 1,400-family weights 0.00 (not solved); collection B half 1 0.64 (solved, answer unanimous); half 2 -0.04 (not solved, as expected: there the right answer does not have the best score).

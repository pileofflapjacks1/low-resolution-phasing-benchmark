# One lysozyme test: fuller measurements, ordinary search, thousands of starts
Written 2026-12-29 (Pacific), before the new weights were finished and before any run.
**This replaces the earlier condition** ("lysozyme only if the growing search wins"), which was not met. **Not a fully fresh test:** the same four crystals were searched on 2026-12-29 (1,400 families, 512 and 1,024 reflections, 256 starts each) without success; then the right phases scored 5,004 and the best false answer 5,018. The image orientation was also chosen earlier with the known structure.

**Data:** L2.pkl, all four crystals, 3.0 A, cell 78.2 78.2 38.4, P43212. Weights rebuilt with the same program and settings, up to 3,000 families instead of 1,400 (all measured ones, about 2,600).
**Search, frozen (`code/fin.py`):** the 1,024 best-linked reflections (`ordering`); random starts; 1,500 sweeps, temperature from where random starts reach 40% to where they reach 95% of their settled score (measured on the data itself); short settling at the end. Highest score is the answer. One run, seed 41.
**Starts: 16,384.** Right starts so far, same kind of search at 1,024 reflections: proteinase K A 1 in 900; crambin 1 in 170 to 1 in 2,048 (hardest case that was still found). With 16,384 starts a rate of 1 in 2,048 is missed with chance 0.03%, and any rate of 1 in 5,500 or better is found with 95% certainty. A failure therefore means "rarer than about 1 in 5,500, or the right answer does not score best", not "impossible".
**Recognised without the known structure if** at least 3 of the 8 best-scoring starts, the winner included, are the same answer (map correlation between answers at least 0.7 over the allowed origins), AND the scrambled run does not do this. Independent starts agree only if they fall into the same deep minimum. Also printed, not part of the rule: the winner's lead over the best start outside its group.
**Scrambled control:** same weights with their signs scrambled (seed 5), same 16,384 starts.
**Pass rule. SOLVED = recognised AND, once the known structure is opened, map correlation at least 0.5 (placed 193L).**
Recognised but below 0.5: false solution, reported as such. Not recognised but 0.5 or more: "right answer on top but not recognisable", not a pass. Otherwise NOT SOLVED. The verdict on recognition is written to the log before the structure is opened.
Afterwards, as a diagnosis only: the score of the right phases against the best false answer (signal limit or search limit).
**Rehearsal beforehand** on crambin 24 draw 12, real and scrambled, 2,048 starts, to check the program and the recognition rule. If the rehearsal shows the rule misfiring, it is changed before lysozyme is run and noted here.
**After this:** no second seed, setting or subset on these crystals.
Expected beforehand: about 20% solved.

## Change before any lysozyme run (from the first 512-start rehearsal, crambin 24 draw 12)
The 3-of-8 rule alone would miss a right answer found once or twice, however clear: here two starts agreed and led everything else by 11 spreads. Added second route: RECOGNISED also if the winner leads the best start outside its own group by at least 3 spreads (standard deviation of all starts). Scrambled crambin gave 0.1. The scrambled lysozyme run must meet neither route.
Full rehearsal, crambin 24 draw 12: real 1,536 starts, 4 of best 8 agree, lead 11.8, RECOGNISED; scrambled 1,024 starts, 1 of 8, lead 0.4, not recognised. Program works; rules final.
Weights ready: all 2596 families, 685437 links (1,400 families gave 309,104 links). Fingerprints: weights 13946cfd31e53bea, program fd9e6793b074f7b7. STARTED Wed Dec 30 06:34:16 UTC 2026.
## Result
Wed Dec 30 07:32:55 UTC 2026: real run finished. RESULT Q3.pkl real starts 16384 best 8 [5768. 5757. 5753. 5750. 5750. 5749. 5745. 5744.] median 5654 sd 26.7 | agreement of best 8 with winner [1.   0.05 0.06 0.02 0.07 0.04 0.05 0.02] | same answer: 1 of best 8, 1 of best 64 | best outside group 5757 | lead over best outside group 0.4 sd | NOT RECOGNISED 3389 s
VERDICT ON RECOGNITION, written before the known structure is opened: NOT RECOGNISED. Answers fingerprint .
Answers fingerprint (saved in another folder than expected, found before opening the structure): 5e6a5a1f5d750632
Structure opened: top answer 0.00 (other hand 0.04, phase error 89 degrees), best of the 64 best answers 0.11. **NOT SOLVED.**
Diagnosis: started from the right phases, the search settles at a median of 5,652 to 5,681 (best 5,707; map correlation 0.43 to 0.51); random starts have median 5,654, best 5,768. The right answer scores like an ordinary false one, 0 to 1 spread above their middle. Signal limit: more starts cannot help.
Scrambled run finished: RESULT Q3.pkl scrambled starts 16384 best 8 [7123. 7119. 7114. 7113. 7112. 7112. 7111. 7110.] median 6996 sd 33.1 | agreement of best 8 with winner [1.   0.01 0.02 0.03 0.06 0.   0.03 0.05] | same answer: 1 of best 8, 1 of best 64 | best outside group 7119 | lead over best outside group 0.1 sd | NOT RECOGNISED 3637 s

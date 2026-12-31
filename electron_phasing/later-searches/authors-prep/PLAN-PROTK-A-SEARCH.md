# Proteinase K collection A with the authors' preparation: search and control for the correction
Written 2026-12-30 after its signal was seen (lead 15.5; the best of the 256 random starts in that check scored 6,744 against 6,778 for the right answer, so it had probably already found it), before this run.
**Why:** the draft correction says collection A is solved from random phases. While writing it I noticed that the scrambled control quoted so far (0.01) came from the growing search. The ordinary search was never run on scrambled data here. A correction to a public paper needs that control.
**Run:** `srch.py`, same settings as the lysozyme search, authors' preparation (`pkAF.pkl`), seeds 61 and 62, up to 4,096 starts each, stopping once recognised. Scrambled copy (`pkAsF.pkl`), seed 61, all 4,096 starts.
**CONFIRMED = both seeds recognised without the structure, map correlation at least 0.5 with 7SKX as published, and scrambled not recognised and below 0.5.** The answer is saved before the comparison. Anything else goes in the draft as it falls.
Not blind: collection A has been searched many times and its structure is known.

## Log
Both seeds recognised within 1,024 starts (8 and 2 right), 0.69 with 7SKX, 28.6 degrees. Scrambled: 4,096 starts, not recognised, 0.02. **CONFIRMED.**

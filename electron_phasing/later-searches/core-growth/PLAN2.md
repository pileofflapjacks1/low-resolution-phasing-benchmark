# Making the growing search work on crambin, then lysozyme once
Written 2026-12-29 (Pacific), before any run. No download.

**Diagnosis sets (known phases allowed):** crambin t_24_1 and t_24_2. **Check sets (not looked at while fixing):** t_20_2, t_24_3, t_24_4, t_20_3 (the last three are new random draws of crystals from image set 1; nothing has been run on them).
What to look at: (a) does the right answer still score best on the reflections the new ordering picks; (b) starting from right groups, at which step are they lost; (c) is the holding temperature too hot. Suspect before looking: the search warms candidates to 0.8 of the typical link strength at each step, and right crambin answers fall apart at about 0.6 (measured on 24 December), against 1.5 to 2 for proteinase K.
**Fix:** at most 6 settings on the diagnosis sets. Any setting must follow from the data by a rule that uses no known phases, the same rule for every protein.
**Pass rule 1 (crambin):** frozen method, one run each on the four check sets. PASS = at least 2 of 4 solved (top answer by score, map correlation at least 0.5) and none of the matching scrambled runs solved. The ordinary search with 256 starts is run on the same sets, so that easy draws are recognised: a set it also solves does not count.
**Pass rule 2 (nothing lost):** proteinase K A, 3,000 families, still solved in 2 of 2 new seeds.
Otherwise STOP and lysozyme is not run.
**Lysozyme, only if both pass, once:** four Apollo crystals, weights rebuilt with all measured families up to 3,000 (same program and settings otherwise), 1,024 reflections, seed 1, frozen method. The answer is picked by score alone and written to a file before the known structure is opened. Solved = map correlation at least 0.5 with the placed 193L. One scrambled run alongside. Reported whatever it is. Not blind in the strict sense: I have opened this structure before.

## Log, diagnosis
Known phases: at the old holding temperature right crambin groups are destroyed at every size (0 of 16 survive); held cooler they survive from 513 reflections, not from 304 or fewer. Cause of the difference: crambin's random starts reach only half their settled score at that temperature, proteinase K's 80%. New phase-free rule: hold where random starts reach a set fraction of their settled score (measured per size). Also the last step was not settled before scoring; fixed.
Right answer's lead over random starts, in their spreads (24_1 / 24_2 / proteinase K A 3,000): 304: 0 / -1 / +5; 513: 2 / 6 / 13; 1,024: 8 / 10 / 36. Six ways of ordering the reflections change this little.
Setting 1 (hold 0.80, 4,096 kept): 24_1 0.06, score 4,157. Setting 2 (8,192 kept, 1,024 kept late): 24_1 0.08, score 4,175; 24_2 0.08, score 4,062. Right answers score about 4,249 on 24_1.
Setting 3: order by weight without amplitude, hold 0.70 (just below where right answers melt), 150 instead of 40 holding sweeps, 4,096 kept, 512 late. Setting 4: same with the older core ordering.
Setting 3, seed 1: 24_2 0.07 (a 0.46 answer in the crowd, not on top); 24_1 0.10.
Setting 4, seed 1: **24_2 SOLVED, 0.70**, score 4,172 against a median of 4,053. 24_1 see below.
Setting 5: setting 4 with twice as many kept (8,192; 1,024 late) and three more holding rounds at full size.
Setting 4 on 24_1: 0.09, score 4,183. Setting 5: 24_1 seed 1 0.07 (score 4,210; right answers 4,249 to 4,274, nearly a tie); **24_2 seed 2 SOLVED, 0.75**, score 4,253.
**FROZEN: setting 5** (`beam5.py WEIGHTS REF peel 64 1600 8192 total SEED set=.7,.95,.5,150,1024 fin`). Sixth setting not used. From here nothing changes.
24_2 with setting 5: seeds 1 and 2 both 0.79.
**Pass rule 1, frozen method:** 20_2 **0.70 solved**; 24_3 **0.80 solved**; 24_4 0.15; 20_3 0.06. Ordinary search, 256 starts each: 20_2, 24_4, 20_3 and 24_2 none right; 24_3 solved by 1 of 256 starts (0.81), so by the rule it does not count. **1 of 4 counts, 2 needed: NOT PASSED. Lysozyme is not run.**
Finished for the record: proteinase K seeds 11 and 12, scrambled copies, and (not in the plan) the ordinary search given the same machine time as one growth run, 2,048 starts, new seeds, on 20_2, 24_2 and 24_3.
**Pass rule 2:** proteinase K A, seeds 11 and 12: 0.85 and 0.85, 20 degrees. PASSED. Scrambled crambin: 0.10, 0.08, 0.06, 0.11, none solved.
**Ordinary search, same machine time (2,048 starts, about 220 s on 4 cores; one growth run about 300 s):** 20_2: 1 right start, top answer 0.50, just on the line; 24_2: 1, top 0.65; 24_3: 18, top 0.81.
**Overall: rule 1 not passed, STOP, lysozyme not run.**

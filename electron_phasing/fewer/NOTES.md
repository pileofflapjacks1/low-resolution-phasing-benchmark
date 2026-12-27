# Fewer crystals: development on image set 1 only (24 Dec 2026)
All numbers use known phases (9PIS) for diagnosis only. Subsets: random crystals from set 1, authors' weights ("t_N_k"); amplitudes and scales from all 40, so slightly optimistic.
| Subset | Relaxed true answer score | Best wrong of 128 starts (3000 sweeps) | Found |
|---|---|---|---|
| 20 crystals, subset 1 | 3397 | 3384 | 0/64 |
| 20 crystals, subset 2 | 3939 | 3809 | 0/128 |
| 24 crystals, subset 1 | 4068 | 3990 | 0/128 |
| 24 crystals, subset 2 | 4095 | 3919 | 0/128 |
24 subset 1, held at T/loc 0.5-0.65 for 16,000 sweeps, 128 copies: 0 found. True answer stays stable up to T/loc ~0.55-0.6, random starts never nucleate: a first-order "hard phase".
Basin (half A, 20 crystals, my weights): solved from the right 256 best-connected phases (not 128), or all phases with ~60 deg error (3/6), 70 deg 2/6, 90 deg 0/6.
Score alternatives: full Gaussian likelihood reduces to the linear score (fitted modulation scale 0.21: the model over-predicts the effect ~5x; per crystal 0.07-1.4; phase of the terms correct). Reweighting by true per-crystal scale: true-answer z 34.0 -> 35.3 only. Map skewness = classical triplet sum (tried before). One-phase relations: 45-54 centric phases, ~chance sign.
Engine: sweep.c, 32 copies side by side, AVX-512, ~6x faster per core; heat-bath draw matched to von Mises (sig2tab.npy).

## Coupled copies (24 Dec 2026, set 1 only): did not reach the answer
32 copies pulled toward their shared average (consensus field gamma), crystal origin pinned by three phases chosen from indices and connectivity only ((7,0,4), (2,0,3), (0,1,1) for subset t_24_1).
- Check from the right answer: coupling holds it and sharpens it (single copy melts at T/loc ~0.6; coupled copies keep cc 0.72-0.77 up to 0.9).
- From random starts: 0 solved in 34 settings, 32 copies each (t_24_1: T/loc 0.45-1.2, gamma 0.3-30, fixed or ramped, 2000-3000 sweeps; t_20_2: T 0.7-1.2, gamma 3-30). Copies agree with each other (agreement up to 1.00) but on wrong answers (cc <= 0.19).
Conclusion: coupling acts like a colder single copy, which falls into the same wrong states. No set 2 test was run, as no method passed development. Stopped here by agreement, to let the author choose the direction.

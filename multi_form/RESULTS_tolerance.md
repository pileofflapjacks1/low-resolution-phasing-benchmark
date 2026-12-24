# Tolerance test result (2026-12-23/24): END by the pre-written rule

Measured data, six lysozyme forms. Phase error of the lowest-misfit run; ~88 = random. Position errors are per form;
relative errors between forms are about 1.5x larger in angle.

Outline wrong, positions exact (3.0 A, one run each): 10 A blur 32; 15 A blur 33; 20 A blur + 20% volume 37;
ellipsoid 34. A rough outline is enough.

Positions wrong, 3.0 A search, exact outline: 0.5 deg/0.25 A 43; 1/0.5 76 (58 after one correction round);
2/1 86 (87 after one).

Both wrong (20 A outline):
| Position error | Method | Phase error |
|---|---|---|
| 0.5 deg / 0.25 A | 3.0 A search, no correction | 47 |
| 1 / 0.5 | coarse-to-fine, at 4 A | 44 (one draw) |
| 2 / 1 | coarse-to-fine, at 4 A | 87 and 75 (two draws; 50-60 at 10-6 A, then lost) |
| 3 / 1.5 | coarse-to-fine, at 4 A | 88 (one draw) |
| 5 / 2 DECISION CASE | as planned, 3.0 A, 3 correction rounds | 88, 89, 88: 0 of 3 |
| 5 / 2 DECISION CASE | position search + coarse-to-fine | 89, 88, 89: 0 of 3 (draw 2 at 4 A; its 3 A step was killed for memory) |

With the exact outline, 2/1 coarse-to-fine reached 48 at 5 A. Coarse-to-fine without position search was run on draw 1
of the decision case only (87 at 5 A).
Note: values are after the last correction round; see tol_dec1.txt and tol_dec2.txt.

What this does and does not show
- The right arrangement fits better than the wrong ones found (misfit about 0.16 against 0.21-0.24 at 8-5 A), so the
  data do seem to contain the answer; my searches did not find it. This is a failure of these searches, not a proof.
- The position search was not confined near its start and drifted far away (18-63 deg). A confined search was not tried,
  because the plan ruled out further variants.
- "Realistic" error sizes are my judgement. One protein. Scale and B still came from the known structures.

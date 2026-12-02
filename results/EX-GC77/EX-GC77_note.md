# EX-GC77 — relaxed knot pairs and the h² step (results)

2026-12-01 | EXPLORATORY | PI CLOSED 2026-12-02 (Richard: "close 75-81.") | Claude | Plan `spec/EX-GC77_plan.md` (PI go-ahead 2026-11-30 02:19 UTC). Ran on the PI's PC (Windows 11, Python 3.13.2, NumPy 2.2.4, SciPy 1.16.1, MSVC kernel): h = 0.2 with 3 workers, h = 0.15 with 2. 52.5 core-h (12.4 + 40.1) against a 60 core-h cap. Our construction; not LaViolette's Model G and not Chain Theory. The Skyrme knot is a reference matter model, not Model Gc.

## Conclusion first

- **Every registered prediction fails, and the run does not measure the pair's gravity.** R(4) = 0.750 at h = 0.2 and 0.992 at h = 0.15; λ* = −8.0 and 3.80; the h² ratio is 0.03.
- **The cause is a design flaw in 77A, not physics.** The plan relaxed each coupled pair and its κ = 0 control separately and assumed the two would then differ "by their wells only". They do not.
  - The direct Skyrme push between the knots (the thing the control exists to remove) is about 2.3–2.7 Newton at these separations, and it changes with how long the pair was relaxed.
  - The coupled relaxations never converged and all ran to the 6-unit cap (in-well charge still rising 0.14–0.19% per unit). The controls stopped at 1.5–2 units, except h = 0.2 mov_0, which also ran to 6.
  - The control's t = 0 push: rest_0 −2.26 Newton (1.5 units of relaxation) against mov_0 −1.26 (6 units) at h = 0.2; at h = 0.15, where both controls stopped early, −2.74 and −2.66.
  - So "coupled minus control" at t = 0 is 2.05 Newton (rest) and 1.06 (moving) at h = 0.2, against 76's clean 0.94 from identical starts. At h = 0.15 both are about 2.3, which is why R happens to sit near 1 there. Neither number is gravity.
  - The likely mechanism is that damped relaxation lets the soft modes of the pair (relative orientation, size) drift, and the drift grows with relaxation time. The records do not store the states, so this is a reading, not a demonstration.
- **One quantity survives, as a reading.** The two coupled moving runs (λ = 4 and 3) were relaxed identically, so their Skyrme pushes nearly cancel in the difference. The t = 0 force difference F(4) − F(3) is −0.037 (h = 0.2) and −0.040 (h = 0.15) of 76's rest pull (0.94 Newton, divided by γ). 76 predicted −0.038 ± 0.006 for this slope. This gives the shift sector's strength but not R(4) itself.
- **What it means.** The h² test (does R(4) − 1 shrink like the lattice stress excess?) is still open. A clean version needs a control with the *identical* matter state: the same relaxed knots with the fields switched off, measured by the t = 0 force (77B's method). That is cheap, because it needs no long evolution.

## Scores (registered, not re-scored)

| | Quantity | Prediction | Result | |
|---|---|---|---|---|
| P1 | λ*, h = 0.2 | 4.186 ± 0.06 | −8.02 | FAIL |
| P2 | R(4), h = 0.2 | 1.006–1.018 (H_GR 1.000 ± 0.004) | 0.750 | FAIL (and not H_GR) |
| P3 | h² ratio | 0.56 ± 0.15 | 0.031 | FAIL |
| P4 | \|R₀(4) − R(4)\| | ≤ 0.003 | 0.219 (h = 0.2), 0.0014 (h = 0.15) | FAIL / pass |
| P5 | Q oscillation in window | ≤ 0.5% | 1.02% (h = 0.2), 1.00% (h = 0.15) | FAIL |

Other registered numbers (`summary.json`):

| | h = 0.2 | h = 0.15 |
|---|---|---|
| windows (rest, mov4, mov3) | 2.8, 2.4, 2.3 | 3.41, 3.12, 2.93 |
| R(3) | 0.771 | 1.031 |
| R₀(4), R₀(3) (77B) | 0.531, 0.549 | 0.994, 1.011 |
| rest F₁ ÷ Newton | 1.57 | 1.55 |

The windows were ended by a steady rise in the in-well charge (the unconverged relaxation continuing), not by breathing. P5 therefore fails by construction: the window ends when Q has moved 1%.

## Checks

- C1: the runner's rest-state SHA and kernel-equality checks ran before the jobs and raised no error; their console output was not saved.
- C2: final field residuals after the last re-solve are 3e-14 to 1.4e-10 (`summary.json`, key `C3`): pass (< 1e-9).
- C3: control energies conserved to 4e-11 (key `C4`): pass (< 1e-8).
- C4: upper and lower ΔP_y (coupled minus control) cancel to 2e-9: pass (< 1e-4).
- C5: 77B's δt = 0.01 against 0.005 agree to 4e-7 or better for the controls, but only to 1.0–1.5e-5 for the coupled runs (key `C5`): FAIL against 1e-6. The difference is far too small to matter for any conclusion here.

## Recompute

- `src/exgc77_recompute.py` (lstsq design matrix, windows rebuilt from the charge histories) reproduces R, λ* and the h² ratio to 1e-13. Shared with the main path: the records.
- The summary was rerun in the cloud from the PC records and matches the PC's `summary.json` to 1e-15.
- `src/exgc77_diag.py` (post hoc) builds the diagnosis above from the records alone: `diag.json`.

## Not done

The identical-matter control (fields switched off on the same relaxed state), h = 0.1, other separations and orientations.

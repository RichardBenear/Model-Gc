# EX-GC72 — does λ* head to 4 as packet stress shrinks? Result

2026-11-29 | EXPLORATORY | PI CLOSED 2026-11-29 (Richard: "close 72 to 74.") | Claude (design, scoring); runs by the PI on his PC | PI go-ahead by running it (PC runner, 2026-11-29). Records: Windows 11, Python and numpy as on the PI's PC (platform string in each JSON). Plan `spec/EX-GC72_plan.md`; code `src/exgc72.py`, `src/run_exgc72.py`; scoring `src/exgc72_summary.py`; recomputation `src/exgc72_recompute.py`. Our construction; not LaViolette's Model G and not Chain Theory.

## Conclusion

No: λ* does not head to 4. It keeps falling in a straight line as the packets' stress shrinks, and lands where the data-driven line said it would. All four registered predictions pass.
- **The low-stress packet.** At m = 1.2 in the larger geometry (Π = 0.018), λ* = 3.816 against the predicted 3.81 ± 0.06. Bending to 4 would have given about 3.95 or more.
- **The dust limit.** A line through the three larger-geometry packets (Π = 0.137, 0.039, 0.018) reaches λ* = 3.77 at zero stress, in both normalisations; the base-geometry line gave 3.70.

For nearly stress-free packets, the pair matches the dust target R = 1 at λ ≈ 3.77–3.78, not at GR's 4. Stress explains how λ* varies with mass, width and speed. It does not remove the offset from 4, which now has the opposite sign for dust (−0.23).

## Scores (gates as registered)

| | Quantity | Prediction | Result | |
|---|---|---|---|---|
| P1 | larger geometry m = 1.2: λ*_E | 3.81 ± 0.06 | 3.816 (slope −0.0421) | PASS |
| P2 | base m = 0.45, λ = 4.7: R_nom | 0.99880 ± 0.0010 | 0.99880 | PASS |
| P3 | base m = 1.0, λ = 3.9: R_nom | 1.00166 ± 0.0010 | 1.00166 | PASS |
| P4 | base m = 1.0, λ = 4, dt = 0.05: R_nom | 0.99800 ± 0.0010 | 0.99800 (below 1) | PASS |

Checks:
- **C1 PASS.** Midpoint depths match m = 0.4 to 0.4%.
- **C2.** v_E is 0.193 and 0.195 for m = 0.8 and 1.2.
- **C3 PASS.** κ matches 71 exactly.

Readings:
- **m = 0.8 (larger geometry).** λ*_E = 3.904 against H_lin's 3.878, using the slope interpolated in Π.
- **Larger-geometry line.** λ*_E = 3.769 + 3.13 Π; nominal λ* = 3.777 + 3.95 Π. H_4 (intercept 4.00) is rejected by both.
- **λ is linear between 3.9 and 4.7.** The brackets confirm 71's crossings: 4.646 for m = 0.45 and 3.945 for m = 1.0. So 71's P1 verdict stands as scored.
- **The λ-slope keeps steepening as stress falls:** −0.028 at m = 0.4, −0.040 at m = 0.8, −0.042 at m = 1.2.
- **Halving the time step changes the heavy-packet R by less than 1e-6** (0.998005 → 0.998004). Its sign below 1 is not a time-step artefact.
- **λ*_GR,** 71's source-balance value (reported only), is 4.06 at m = 1.2. The lattice is 0.25 below it, consistent with 71's δ.

## Recomputation

The design-matrix F₁ reproduces every R and λ* to 1e-9. v_E by free evolution over t = 1 agrees with the t = 0 derivative to 3e-9. Late window (t ≥ 2):
- m = 1.2 λ*_E is 3.827, and the intercept is 3.78 (nominal 3.79).
- P2 R is 0.99888.
- P3 R is 1.00244 (inside its band, 1.00066–1.00266).
- P4 R is 0.99879.

Shared dependencies: records, builders, `Hm`.

## Deviations

- **Budget overrun.** The runs used 6.12 core-h against the 2.5 core-h cap. They ran 8 at a time on the PI's PC, where each larger-geometry run took about 3430 s, against 1450 s measured on the cloud container. The plan budgeted from cloud wall times. The cap was exceeded by 3.6 core-h, and this is recorded, not smoothed over. The run set itself is exactly as registered.
- The runs were made by the PI on his PC, not by Claude.

## What it means (post hoc, not scored)

- **The packet-stress effect is real and quantitative.** One straight line in Π describes every packet we have run in both geometries, and it predicted a held-out packet to 0.006.
- **Dust needs λ ≈ 3.77, a shift response about 6% too strong.** This is the cleanest statement of the lattice's shift-sector offset so far. It is not a lattice-spacing effect at this level: the larger geometry is the same physics at 1.5× resolution, and moved the intercept from 3.70 to 3.77.
- **Not yet tested:** whether a genuinely bound, stress-free body gives the same 3.77. Neither is a derived linearized-GR pair force (Codex's priority 1). Both remain the routes to tell a lattice shift offset from a remaining modelling choice.

## Review corrections (after `review/EX-GC72_codex_review.md`, 2026-11-29)

- **Two errors fixed above.** The late-window P3 value (1.00244) is inside its band; the note had said outside. The time-step change is below 1e-6, not 4e-6. Neither affects a verdict.
- **The intercept is an extrapolation.** The data show λ* = 3.816 at Π = 0.018. That rules out a return close to 4 by that stress, but not curvature nearer zero. The three-point line has only two independently measured slopes, because m = 0.8 borrowed an interpolated slope. Window and normalisation variants are sensitivities, not a total uncertainty.
- **Withdrawn as premature:** "the shift response is about 6% too strong" and "not a lattice-spacing effect at this level". Two geometries with different packet sets cannot establish either. R = 1 is an operational dust target for fitted momentum responses of extended, spreading packets; GC72 does not establish GR's value of that observable at this separation, field strength and window.
- **Velocity convention.** For base m = 1.0, even λ = 3.9 gives R_E = 0.99909, so its measured-velocity crossing (3.875) is still outside the sampled interval. The nominal crossings are bracketed.
- **Budget.** The 6.12 figure is summed concurrent job wall time, a proxy for core-hours. Future PC budgets should come from a timed pilot on that machine.

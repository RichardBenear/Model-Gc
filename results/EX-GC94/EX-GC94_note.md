# EX-GC94 Stage A — smoothed mass sources: linear-response monopole screen

2026-12-03 | EXPLORATORY | Claude | [Plan](../../spec/EX-GC94_plan.md) (with pre-screen implementation notes, commit 218b3cf). PI go-ahead for Stage A only. **PI CLOSED 2026-12-03 20:40 UTC** (Richard: "close GC94"), with the Codex review corrections applied; Stage B not run. Our construction; not LaViolette's Model G and not Chain Theory.

## Result in brief

- **Benchmarks pass (gate open).** The new momentum-space engine reproduces 93's exact results: B1 kernel 2.9e-9, B2 bare-defect charge 6.6e-10, B3 total charge 1.7e-12, B4 σ = 1 charge 5.7e-8 (requirements 1e-6 / 1e-6 / 1e-8 / 1e-6).
- **No window in any (σ, L).** No ray has even 3 consecutive qualifying steps. Stage B does not trigger.
- **But smoothing does what was hoped for the sign.** For every σ ≥ 0.75, the linear forecast is **attractive at every step on all three rays in every box** (8 to 32). The bare defect and σ = 0.5 still repel along some rays.
- **Why there is no window: two ranges do not overlap at L ≤ 32.** The profile force equals the monopole force within 2% (W1) only beyond r ≈ 7.5 (σ = 1) to 10.5 (σ = 2). The periodic images stay within 5% (W3) only up to r ≈ 6.5–7 at L = 32. ~~W2 (directions agree) fails for the same reason: beyond r ≈ 7 the images differ by direction. The window would need a box of roughly L ≈ 48–64.~~ [Correction, Codex review: an ideal lattice Poisson point charge scored the same way also fails at L = 32 and 48 and first passes at L = 64. Finite box, ray sampling, interpolation and lattice anisotropy together cause the failure. It is not images alone, and L = 64 is the first box where the scoring can pass even for a known monopole.]

So under the frozen reading, the outcome is **"No window for any σ ≤ 2 at L ≤ 32"**. The frozen interpretation attached to that outcome says the source construction then needs rethinking. The diagnosis below (not scored) points the other way: the monopole regime is there (W1 holds on every ray beyond r ≈ 8–10). ~~What fails is the box, not the source.~~ [Correction, Codex review: the failure cannot be assigned solely to the source or solely to images; the scoring fails an ideal monopole at L = 32 too. A far-field monopole is plausible, not established.] I flag this so the PI can decide which reading to carry forward. The registered reading is not changed.

## Benchmarks (gate, computed in the run before the screen)

| | Check | Value | Requirement | |
|---|---|---|---|---|
| B1 | â(q) vs 93's response columns (FFT), L = 8 / 10 | 2.27e-9 / 2.90e-9 | ≤ 1e-6 | pass |
| B2 | bare defect first-order charge, engine vs full-diagonalisation ±h (Richardson spread 4.4e-11), L = 8 | 6.56e-10 | ≤ 1e-6 | pass |
| B3 | engine total charge vs −4⟨m³/(λ + m²)^{3/2}⟩, L = 8 / 10 | 1.7e-12 / 6.8e-13 | ≤ 1e-8 | pass |
| B4 | σ = 1 charge, engine vs full diagonalisation (spread 4.1e-9), L = 8 | 5.72e-8 | ≤ 1e-6 | pass |

## Screen

Counts of qualifying steps per criterion (all three rays together; steps per box = 9, 12, 21, 33, 45 for L = 8 … 32) and the longest run on any ray:

| L | σ | \|Q\|/Σ\|q\| | W1 | W2 | W3 | W4 (attractive) | longest run | window |
|---|---|---|---|---|---|---|---|---|
| 32 | 0 | 0.010 | 16 | 0 | 13 | 36/45 | 0 | no |
| 32 | 0.5 | 0.047 | 33 | 3 | 13 | 43/45 | 0 | no |
| 32 | 0.75 | 0.240 | 32 | 1 | 13 | 45/45 | 0 | no |
| 32 | 1.0 | 0.357 | 32 | 1 | 13 | 45/45 | 0 | no |
| 32 | 1.5 | 0.572 | 32 | 2 | 13 | 45/45 | 0 | no |
| 32 | 2.0 | 0.758 | 26 | 6 | 13 | 45/45 | 0 | no |
| 24 | 0 / 0.5 / 0.75 / 1 / 1.5 / 2 | 0.010 / 0.047 / 0.243 / 0.361 / 0.579 / 0.767 | 7 / 19 / 19 / 16 / 14 / 15 | 0 / 0 / 0 / 0 / 0 / 4 | 9 each | 24 / 31 / 33 / 33 / 33 / 33 of 33 | ≤ 1 | no |
| 16 | 0 … 2 | 0.011 … 0.844 | ≤ 2 | 0 | 6 each | 11 / 19 / 21 / 21 / 21 / 21 of 21 | 0 | no |
| 10 | 0 … 2 | 0.015 … 0.979 | 0 | 0 | 2 each | 5 / 10 / 12 / 12 / 12 / 12 of 12 | 0 | no |
| 8 | 0 … 2 | 0.022 … 1.000 | 0 | 0 | 1 each | 3 / 7 / 9 / 9 / 9 / 9 of 9 | 0 | no |

Where W1 and W3 hold at L = 32, σ = 1 (axis ray; F_PK/F_MK and F_MP/F_MP,∞ at the step mid-distance r):

| r | 4.5 | 5.5 | 6.5 | 7.5 | 8.5 | 9.5 | 10.5 |
|---|---|---|---|---|---|---|---|
| F_PK/F_MK (W1 needs 0.98–1.02) | 1.21 | 0.94 | 0.95 | 0.98 | 0.99 | 1.00 | 1.00 |
| F_MP/F_MP,∞ (W3 needs 0.95–1.05) | 0.99 | 0.98 | 0.96 | 0.94 | 0.91 | 0.86 | 0.80 |

The face and body rays look the same (W1 from r ≈ 7.8; W3 to r ≈ 6.4). At σ = 2 the near-field departure lasts longer (F_PK/F_MK 1.18 at r = 6.5, 1.07 at 8.5, 1.00 from 10.5).

## Forecasts (made before running)

- **S1** (|Q|/Σ|q| rises monotonically with σ, > 50% by σ = 1.5): **right** in every box (L = 32: 0.010, 0.047, 0.24, 0.36, 0.57, 0.76).
- **S2** (no window for the bare defect): **right**.
- **S3** (no window at L ≤ 10; a window at L = 24 or 32 for σ ≥ 1): the first half is right but **uninformative**, as noted before the run (W2 makes it impossible at L ≤ 10). The second half is **wrong**: no window at L = 24 or 32.

## Readings (not scored)

- **Net charge.** Q/δ is fixed by the box, not by σ: −0.011887 (L = 8), −0.0083715 (10), −0.0058695 (16), −0.0054773 (24), −0.0054288 (32), the same for every σ to ≤ 1e-6 relative except σ = 0.5 (0.2% smaller; probably because its Gaussian weights put a slightly different total on each cell type, and the response at k = 0 depends on the type). Smoothing does not change the net charge. [Codex note: σ = 0 is the anchored 93 defect while σ > 0 samples a Gaussian at cell centroids, so going from σ = 0 to σ > 0 changes centring as well as width; σ = 0.5 vs 0.75 is the clean smoothing comparison.] It removes the sign-alternating part: the staggered fraction Σ q(−1)^{x+y+z}/Σ|q| drops from 0.97 (σ = 0) to 0.05 (0.75) and 1e-4 (1.0).
- **What is left after smoothing.** The residual is a smooth, sign-changing halo over roughly the vacuum's response length (1/m = 5). Out to r ≈ 7–10 it makes the force up to about 2.8× the monopole value at σ = 1 (r ≈ 2.5–3.5) and up to 1.18× at σ = 2 (r ≈ 6). Beyond that the monopole takes over.
- **Full kernel vs Poisson.** For σ ≥ 1, F_PK/F_PP is 0.91–1.06 at every step at L = 32 and within 1% for r ≥ 9.5. The long-wave stiffness alone carries the far force, as in 92.
- **F·r² in Newtonian units** (4πK F r²/Q²) on the L = 32 axis for σ = 1: 0.92 at r = 5.5 and 0.93 at 7.5, then falling with the images (0.86, 0.73, 0.50 at 9.5, 11.5, 13.5). No inverse-square claim is possible from these boxes.

## Cost and deviations

- 1609 CPU-s in the workers (L = 32 kernel 1190 s; the two full-diagonalisation benchmarks 159 s) plus the main process and development checks: about **0.5 core-h** of the 2 core-h cap; 20 min wall on 4 workers.
- **Disclosed peek.** After the implementation notes were committed, and before the full run, I ran a smoke test of the screen at L = 16 (σ = 0, 1, 2) and looked at its output. The criteria and the code were not changed after it.
- The structural W2 limit at L ≤ 10 (Stage B can never trigger) was recorded in the plan before the run.
- Kernels (`partial/kernel_L*.npz`, 6.8 MB) stay out of git; they are recomputed by `python src/exgc94.py` in about 20 min.

## Files

`src/exgc94_lr.py` (engine), `src/exgc94.py` (benchmarks + screen), `results/EX-GC94/EX-GC94_results.json` (every step, every criterion), `EX-GC94_profiles.npz` (charge profiles at L = 10, 16), `run.log`.

## What this suggests next (for the PI; not run)

1. **The same screen in a larger box, with no exact diagonalisation.** The engine costs about L⁶ (classes × L³). L = 48 needs about 3–4 core-h and L = 64 is impractical. A cheaper equivalent is to evaluate W1 and W2 with the infinite-lattice kernel (images removed analytically from the far field, where F_PK ≈ F_PP). That would say directly whether the monopole regime from r ≈ 8 onward is direction-independent and inverse-square. [Correction, Codex review: a far-field approximation must have its error quantified against exact finite-box DK forecasts first; using Poisson to supply the far field and then recovering Poisson is only a consistency check.]
2. **The exact check then needs a large-box solver.** The plan already names this: a solver benchmarked against 93's L = 8 and 10, with a quantified truncation error on the connected force (Codex).
3. **Or move up the roadmap now.** The finding that matters for the knot step is already here: once the cell-scale alternation is smoothed away (σ ≳ 0.75), the counted DK vacuum attracts in every direction, and the far force is fixed by the net charge and the long-wave stiffness. ~~A relaxed Skyrme knot is a smooth source of size ≳ 1, so the same should hold for it.~~ [Correction, Codex review: a knot's smooth energy density does not determine its lapse-charge profile. The isolated knot's charge must be measured under the same coupling before the Gaussian result is carried over.]

## Codex review (2026-12-03, `review/EX-GC94_codex_review.md`)

**Verdict: Stage A accepted as a linear-response screen.** Codex re-scored the archived step forces: 480 of 480 sampled steps for σ = 0.75–2 are attractive; the longest fully qualifying run on any ray is one step; Stage B correctly not triggered. S1 and S2 supported, S3's substantive window prediction missed; the L ≤ 10 part was structurally decided and the L = 16 peek limits any "all unseen" claim.

**Independent control.** An ideal lattice Poisson point charge, scored with GC94's own steps, interpolation and L = 256 reference, gives the longest runs (axis/face/body) 0/0/0 at L = 32, 2/0/2 at 48, 8/3/4 at 64 and 12/7/6 at 80. So the frozen window test fails even a known monopole at L ≤ 48. Corrections made above (struck text plus notes): the failure is not attributable to images alone or to the source alone; the earlier "L ≈ 48–64" becomes "L = 64 is the first box where the scoring can pass"; the σ = 0 → σ > 0 change alters centring as well as width; a far-field approximation needs a quantified error; a knot's charge must be measured, not assumed from the Gaussian result.

**Codex next (updated after PI discussion): move directly to two bound Skyrme knots.**
1. Calibrate one relaxed knot's lapse-charge profile (vary the local firing rate, measure the energy change); combine with the DK vacuum response to forecast two copies; choose box and separations where profile ≈ net-charge force, images are small and the signal clears the floor (the L = 64 Poisson control shows this is achievable for an ideal monopole).
2. Freeze separations, directions and predicted forces before any pair; test with the GC78 subtraction (field active vs held flat, same knot and velocity configurations); report total and field-induced forces; no coupling fitted to pair data.
3. Benchmark any long-distance approximation of the DK response against the full response where both are accessible.
A small-box exact smooth-source pair test (sign and amplitude, including a direction where 93's bare defect reversed) remains available as a separate diagnostic with its own protocol.

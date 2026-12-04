# EX-GC95 — two bound Skyrme knots attracting through the Dirac–Kähler vacuum (results)

2026-12-03 | EXPLORATORY | Claude | [Plan](../../spec/EX-GC95_plan.md) (Revision 1 and pre-measurement implementation notes; PI go-ahead 21:00 UTC, cap 3 core-h). **PI CLOSED 2026-12-03 22:19 UTC** (Richard: "close gc95 and run 96"), with the Codex review corrections applied. About 0.9 core-h used (calibration 0.19, measurements 0.63, post hoc diagnostic about 0.05, development checks about 0.05). Cloud, Linux, Python 3.13, numpy 2.x (versions in each record). Our construction; not LaViolette's Model G and not Chain Theory. The Skyrme knot is a reference matter model, not Model Gc.

## Conclusion first

- **Two bound knots attract through the induced DK field, as 1/d², the same in every direction tested.**
  - All 12 scored pairs are resolved attractive (P4 passes).
  - The force falls with exponent −2.007 over d = 6–20.
  - The axis and face-diagonal forces agree to ≤ 3.4e-4 at matched separation (P5b passes).
- **The absolute strength misses the forecast by a constant 4.4%** (P3 and P5a fail).
  - The measured pull is 0.953–0.957 of the forecast at every d ≥ 8, on both rays and at both strengths.
  - At d = 6 it is 0.969, where the knots' charges overlap by 1%.
  - The miss does not depend on strength (P6 fails: the residual ratio is 0.93–0.98, not 0.3–0.7). So it is not the mutual-field effect I forecast; it is a fixed factor.
- **Diagnosis (post hoc, named in the frozen interpretation).** The miss is a lattice mismatch between the knot's **active** charge and its **passive** response.
  - The active charge is the one that sources N: Q = Σ ∂E/∂N = ρ + 3p, which is 1.064 E at h = 0.2.
  - The passive response is the force the knot feels. One knot in a uniform imposed gradient feels a force set by Q_pass = 1.2250 = **0.9575 Q** = 1.019 E.
  - That factor reproduces the pair miss: measured/forecast ÷ 0.9575 = 0.996–0.999 at every d ≥ 8 and both strengths.
  - At h = 0.15 the gap shrinks from 4.25% to 2.25% (ratio 1.89, against 1.78 for h²; the pair reading at h = 0.15 is 0.975). ~~So active and passive charges should coincide in the continuum, as 75's stress excess does.~~ [Correction, Codex review: two spacings and one finer-grid pair at a different distance support a lattice-mismatch explanation; continuum convergence is still open. The gradient diagnostic is retrospective and shares the force estimator with the pair runs.]
- **What it means.** A single bound knot's separately measured properties forecast the pull on another knot with no pair fit: the sign, the 1/d² law, the direction independence, and the strength to about 4%. The 4% is a known kind of lattice artefact, shrinking roughly as h². The registered amplitude test still fails, because I forecast with the active charge only and never checked the passive side before running.

## Scores (registered, not re-scored)

| | Quantity | Prediction | Result | |
|---|---|---|---|---|
| P1 | S1a–S1b calibration checks | as listed | all pass (FD charge 8.5e-8; dense solve 4.9e-15; Bessel vs periodic ≤ 2.8e-6; unit check 5.0e-6; K_tr vs 90 2.0e-4) | PASS |
| P2 | solve ≤ 1e-10, δt ≤ 1e-3, SHA, self-force ≤ 0.5% of the weakest pull | holds | all hold (self-force ≤ 0.155%, δt ~~≤ 1e-6~~ ≤ 2.53e-6 relative [Correction, Codex review]) | PASS |
| **P3** | **F_grav vs F_pred within 2% + u, every scored pair** | holds | **0/12** (all ≈ −4.4%; −3.1% at d = 6) | **FAIL** |
| **P4** | **resolved attraction at every pair** | holds | **12/12** (u ~~≤ 0.15%~~ ≤ 0.162% of the pull [Correction, Codex review]; every pull ≥ 618 u) | **PASS** |
| **P5a** | **mean F/F_mono over the window within ±2% of 1** | holds | 0.9569 | **FAIL** |
| **P5b** | **axis exponent −2.00 ± 0.04; face vs axis at matched d within 2%** | holds | −2.0072; −3.4e-4, +1.5e-4, +7e-5 | **PASS** |
| P6 | ρ(κ₀/2)/ρ(κ₀) in 0.3–0.7 | mutual-field residual | 0.93, 0.97, 0.98 (conclusive) | FAIL (the residual is not strength-dependent) |

Frozen interpretation: the branch "**P4 passes, P3 or P5 fails**: the knots attract, but the knot side of the forecast misses; diagnose with P6, the N = 1 vs actual-strength readings, the self-force control and the accel75/dens75 lattice consistency."

## Measurements (lower-knot force along u; positive = attraction; δt = 0.005)

| pair | d | F_grav | F_pred | measured/forecast | ÷ 0.9575 (post hoc) | charge overlap |
|---|---|---|---|---|---|---|
| axis, κ₀ | 6 | 4.2665e-4 | 4.4021e-4 | 0.9692 | 1.0122 | 9.8e-3 |
| | 8 | 2.3605e-4 | 2.4762e-4 | 0.9533 | 0.9956 | 7.8e-4 |
| | 10 | 1.5140e-4 | 1.5847e-4 | 0.9554 | 0.9978 | 5e-7 |
| | 12 | 1.0518e-4 | 1.1005e-4 | 0.9557 | 0.9981 | 7e-9 |
| | 16 | 5.9193e-5 | 6.1905e-5 | 0.9562 | 0.9986 | 0 |
| | 20 | 3.7895e-5 | 3.9619e-5 | 0.9565 | 0.9990 | 0 |
| face, κ₀ | 8.49 | 2.1000e-4 | 2.2011e-4 | 0.9541 | 0.9964 | 2.6e-3 |
| | 11.31 | 1.1829e-4 | 1.2381e-4 | 0.9554 | 0.9978 | 4e-6 |
| | 15.84 | 6.0395e-5 | 6.3168e-5 | 0.9561 | 0.9985 | 0 |
| axis, κ₀/2 | 6 | 2.1726e-4 | 2.2367e-4 | 0.9713 | 1.0144 | 9.8e-3 |
| | 10 | 7.7021e-5 | 8.0523e-5 | 0.9565 | 0.9990 | 5e-7 |
| | 16 | 3.0099e-5 | 3.1454e-5 | 0.9569 | 0.9994 | 0 |
| reading: h = 0.15, κ₀ | 9.9 | 1.5350e-4 | 1.5740e-4 | 0.9752 | 0.9976 (÷ 0.9775) | 1e-6 |

- The Skyrme push (F_off) cancels exactly in F_grav (same matter arrays, SHA-checked).
- Uncertainties u(d) are 1.5e-5 to ~~1.5e-3~~ 1.62e-3 [Correction, Codex review] of the pull. The rounding floor is negligible (ε_F = 2.6e-18).
- At d = 6 (and d = 8.49 on the face diagonal) the product-ansatz charge map differs from the sum of the isolated maps by up to 1% of the peak. This is the overlap flagged in R3. It accounts for the 1.3% excess there.

## Diagnostic: active vs passive charge (post hoc, not scored)

`src/exgc95_gradcheck.py`: one rest knot, N = 1 + g y with g = 1e-4 and 5e-5, the same t = 0 momentum-rate estimator over the whole box, fields on minus off.

| h | Q (active, ρ + 3p) | E | Q_pass = −F/g | Q_pass/Q | Q_pass/E |
|---|---|---|---|---|---|
| 0.2 | 1.27939 | 1.20240 | 1.22505 | 0.9575 | 1.0188 |
| 0.15 | 1.26113 | 1.21710 | 1.23281 | 0.9775 | 1.0129 |

The response is linear in g to 3e-10. The passive charge lies between E and Q, and its gap to Q shrinks by 1.89× from h = 0.2 to 0.15 (h²: 1.78).
- In the continuum, a static soliton's passive response to a lapse gradient is −∫ q ∇N, with the same q that sources N.
- On the lattice, the force stencil (`accel75`) and the momentum density do not reproduce the energy-derivative charge (`dens75`) exactly.

This is the accel75/dens75 consistency check the frozen interpretation named.

## Readings (not scored)

- **N = 1 (weak-limit) charges** overstate the forecast by 3.3% (κ₀) and 1.6% (κ₀/2). The own-field charge reduction (Q_κ = 1.2589 vs Q₀ = 1.2794) was needed.
- **Full DK kernel vs Poisson-only:** they differ by ≤ 8.5e-4 (axis, d = 6) and ≤ 6e-5 (face diagonal). That is 20–2000× below the observed miss, so this test does not distinguish the DK field law from Poisson (as Codex said).
- **Continuum check of the forecast:** F_pred vs κQ_κ²/(4πd²) is within 1.6e-5 at every d (recompute).
- **In mass units:** the measured pull is about 1.05 κE²/(4πd²) at h = 0.2 (active 1.047E × passive 1.019E × the field's own small reduction).
- **GC78 (possible link, not tested):** 78's rest pull was 0.944 and 0.964 "of Newton" at h = 0.2 and 0.15. Those deficits are of the same size and trend as the active/passive gap found here. 74 attributed about 8% of a force miss to the fixed-wall box. An active/passive lattice mismatch may be part of 78's shortfall. I have not checked this.

## Recompute

`src/exgc95_recompute.py` goes from the raw records (`results/EX-GC95/records/`) to the ratios and slope, and checks the forecasts against the continuum monopole without the lattice Green function. Measured/forecast and the slope (−2.00717) match the main scorer. It shares the measurement records and the calibrated Q_κ with the main path. This is same-author recomputation, not independent replication.

## Deviations and disclosures

- Implementation notes were written after Stage 1 and before any measurement-stage job:
  - residual definition;
  - unit-check bound 1e-5 instead of 1e-6;
  - full Bessel table;
  - periodic check at L = 384/512/640;
  - h = 0.15 reading at d = 9.9;
  - check flags cast to booleans after a print crash.
- While the measurement ran, I saw the first pair results (ax40, ax50) in the log before scoring. Nothing was changed after that. The gradient diagnostic was designed after seeing the 4.4% miss and is labelled post hoc.
- My stated residual forecast (−0.4% at d = 6, from the mutual field) was wrong in kind: the residual is a fixed −4.4%.
- In the plan, R5 expected full-DK vs Poisson-only to differ by ≤ 1e-4. It is 8.5e-4 on the axis at d = 6. This is a reading and does not affect scoring.

## Next (for the PI; not run)

1. **A passive-charge-aware forecast, prospectively.** Calibrate both charges of one isolated knot (active by ∂E/∂N, passive by the uniform-gradient response) and forecast new pairs, for example other separations, orientations, or h = 0.1. The post hoc agreement here (≤ 0.4% at d ≥ 8) suggests it would pass.
2. **Make active = passive by construction.** Derive the force stencil and the momentum from the same lattice action as the charge (a variational integrator), so that the two agree at every h. That would remove the artefact rather than calibrate it.
3. **The roadmap's equivalence-principle step** fits naturally here. It compares inertial mass (response to an imposed force) with these two gravitational charges, for relaxed and excited knots.

## Files

- `src/exgc95.py` (calibration and measurement);
- `src/exgc95_score.py`;
- `src/exgc95_recompute.py`;
- `src/exgc95_gradcheck.py`;
- `results/EX-GC95/` (calibration, results, recompute, gradient check, records, logs).

`local_raw/EX-GC95/qkappa.npz` (actual-strength charge maps) stays out of git; `calibrate` regenerates it.

## Codex review (2026-12-03, `review/EX-GC95_codex_review.md`)

**Verdict.** Codex recomputed everything from the raw records with a standalone JavaScript path, which did not import any of our code. The results:
- The archived measurements verify an attractive lapse-induced force at all 12 scored pairs. Each pull is at least 618× its pointwise uncertainty.
- The axis exponent is −2.00717, or −1.99674 if d = 6 is omitted.
- The two rays agree within 0.034%.
- The active-charge forecast fails the amplitude test at every pair: 4.31–4.67% low for d ≥ 8, against effective tolerances of 2.001–2.155%.
- P5a and P6 fail; P1, P2, P4 and P5b pass.
- The post hoc passive-charge diagnostic "accounts for most of the deficit" and warrants a prospective test of the passive response.

**Corrections and caveats (accepted; applied above or recorded here):**
- **Passive explanation.** It is quantitatively consistent but post hoc. The gradient experiment shares the force estimator with the pair runs, and continuum convergence is open (struck text above). After the passive adjustment, the two d = 6 rows remain 1.22% and 1.44% high, where the charge overlap is 0.98% of peak. Overlap is a plausible contributor, not shown.
- **Bounds were slightly tight in the note.** The δt change is ≤ 2.53e-6 and u/pull is ≤ 0.162% (corrected above). The classification is unaffected.
- **Field-solve residual.** The recorded residual is a Green-preconditioned fixed-point update. It does not bound the original equation's charge-normalised residual by the same number, and the plan's implementation note was wrong to call it "equivalent" (corrected there). The direct control is the measured force change under tightening, ≤ 5.3e-16.
- **Floor.** The unscored floor used the knot displaced to the lower pair position with the half-box cut, not the centred knot that R3 describes. This deviation was not recorded before. The scored results also survive the plan's 1e-13 fallback floor.
- **Scorer gates.** The scorer computes the P5 window flag but does not apply it, or the P1/P2 gates, to the verdicts. The outcome is unchanged here, because every pair is present, in the window, resolved and passes the controls. A partial rerun would need explicit gating; the scorer now asserts the gates.
- **Poisson-only substitution.** The largest effect, including recalibration of the charge, is 0.0851%. That exceeds the anticipated 0.01%, but it is small next to the deficit and the tolerance. The test cannot distinguish the DK field law from Poisson. The force scale uses the declared coupling.

**Codex's bottom line.** The archive supports an initial, approximately inverse-square lapse-induced pull for the tested static product states and rays. The registered isolated active-charge amplitude forecast fails. The passive-charge explanation is consistent with the measurements at the tested spacings and remains a post hoc diagnosis.

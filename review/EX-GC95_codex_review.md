# Independent results review — EX-GC95

**Verdict.** The archived measurements verify an attractive lapse-induced force in all 12 scored pairs, with an axis exponent of −2.00717 and agreement between the two tested rays within 0.0342%. The active-charge forecast fails the registered amplitude test at every pair. For separations of at least 8, the measured force is 4.31–4.67% below that forecast. A separately configured, post hoc single-knot gradient diagnostic accounts for most of the deficit. Its agreement warrants a prospective test of the passive response.

Reviewed [run revision `7d4d88c`](https://github.com/RichardBenear/Model-Gc/commit/7d4d88cdb1d784997ef8e332a73c06112caacb80) in [PR #113](https://github.com/RichardBenear/Model-Gc/pull/113), the [plan and Revision 1](../spec/EX-GC95_plan.md), the [pre-run review](EX-GC95_plan_codex_review.md), all four GC95 source files, and the complete tracked [GC95 archive](../results/EX-GC95/), including all 19 raw records, calibration, logs, index, scored and recomputed results, and the gradient diagnostic.

## Independent calculation

I used a standalone JavaScript calculation from the raw records and frozen calibration, without importing the simulation, scorer, or same-author recompute. The records supply momentum-rate estimates and calibrated energies. This verifies the reported result from archived observables. It does not rerun the field solves, RK4 trajectories, or gradient experiment.

1. Reconstruct each separation as `d = 2js`, with `s = h` on the axis and `s = √2 h` on the face diagonal. Recompute the lower-knot force as `[E(−2s) − 8E(−s) + 8E(+s) − E(+2s)]/(12s)` from the archived energy samples about that separation. Use the same formula for the archived monopole energies. The sign follows from increasing the separation by moving the lower knot opposite the force projection. The recovered forecasts agree with the published values within 2.5 × 10⁻¹⁵ relative. An independent continuum comparator, `0.01 × strength factor × Qκ²/d²`, differs from the full forecast by at most 1.563 × 10⁻⁵ relative.
2. Subtract the raw fields-off momentum rate from the raw fields-on rate at Δt = 0.005. Compute the Δt and field-solve contributions from the other raw rates. Add their absolute values, the absolute closest-cut baseline for the corresponding ray and strength, and three times the floor εF. The three unscored floor variants give εF = 2.6021 × 10⁻¹⁸. Compare the result with the two-sided P3 bound and the P4 sign threshold.
3. Fit the full-strength axis slope using the covariance of log separation and log force divided by the variance of log separation. Compare face-diagonal values to linearly interpolated axis values of `d²F`, using axis/face − 1. Compute the P5a mean over the nine full-strength rows and form the half/full forecast residual ratios at the three shared separations.

| Record | d | Field-induced force | Measured / forecast | Effective P3 tolerance | Measured / passive-adjusted forecast |
|---|---:|---:|---:|---:|---:|
| ax15 | 6.000 | 4.266489e-4 | 0.96920 | 2.014% | 1.01220 |
| ax20 | 8.000 | 2.360485e-4 | 0.95328 | 2.025% | 0.99557 |
| ax25 | 10.000 | 1.514001e-4 | 0.95536 | 2.039% | 0.99774 |
| ax30 | 12.000 | 1.051781e-4 | 0.95571 | 2.056% | 0.99811 |
| ax40 | 16.000 | 5.919258e-5 | 0.95619 | 2.099% | 0.99861 |
| ax50 | 20.000 | 3.789548e-5 | 0.95650 | 2.155% | 0.99893 |
| fa15 | 8.485 | 2.100035e-4 | 0.95410 | 2.001% | 0.99642 |
| fa20 | 11.314 | 1.182924e-4 | 0.95543 | 2.002% | 0.99782 |
| fa28 | 15.839 | 6.039507e-5 | 0.95610 | 2.004% | 0.99851 |
| ax15_half | 6.000 | 2.172554e-4 | 0.97130 | 2.014% | 1.01439 |
| ax25_half | 10.000 | 7.702116e-5 | 0.95651 | 2.038% | 0.99895 |
| ax40_half | 16.000 | 3.009864e-5 | 0.95690 | 2.098% | 0.99935 |
| ax33_h015 | 9.900 | 1.535030e-4 | 0.97523 | 2.039% | 0.99763 |

The last row is the unscored finer-grid reading. The last column is post hoc and has no effect on the registered scores.

## Scores and controls

| Test | Verdict | Independent check |
|---|---|---|
| P1 calibration | Supported by archive | Charge finite-difference error 8.51 × 10⁻⁸, dense-solve agreement 4.9 × 10⁻¹⁵, and maximum Bessel versus periodic-extrapolation force discrepancy 2.773 × 10⁻⁶. The Green-function and dense-solve checks are archived results. |
| P2 measurement | Pass on archived controls | Largest strict fixed-point update 9.79 × 10⁻¹³, timestep change 2.53 × 10⁻⁶ relative, solve-tightening impact 5.29 × 10⁻¹⁶ in force units, and closest-cut baseline at most 0.155% of the weakest forecast in its group. All matter-integrity flags are true. |
| P3 amplitude | Fail, 0/12 | Effective tolerances are 2.001–2.155%. Even the smallest relative miss, 2.87% at half strength and d = 6, exceeds its bound. |
| P4 sign | Pass, 12/12 | Field-induced force is positive in every scored pair and at least 618 times its pointwise uncertainty. Signed fields-on rates remain outward for some pairs, including d = 6 at full strength. |
| P5a normalization | Fail | Mean measured/lattice-monopole force is 0.956879, below 0.98. |
| P5b shape and direction | Pass | Six axis distances span d = 6–20 and bracket all three face-diagonal distances. Slope −2.007166 and matched-ray differences −0.03414%, +0.01508%, +0.00712%. Omitting d = 6 gives slope −1.99674. |
| P6 strength dependence | Fail | Half/full residual ratios are 0.93169, 0.97409, 0.98385 at d = 6, 10, 16. These exceed the registered 0.3–0.7 band by far more than the control uncertainties. |

## Interpretation and protocol caveats

- The post hoc imposed-gradient records give passive charge from `−F/g`, with passive/active ratios 0.957523 at h = 0.2 and 0.977544 at h = 0.15. Multiplying the frozen forecast by that factor once, for the receiving knot, leaves ratios of 0.99557–0.99935 for d ≥ 8 at h = 0.2 and 0.99763 in the finer-grid reading. The two d = 6 rows remain 1.22% and 1.44% high after this adjustment, where the product-state charge map differs from the isolated-map sum by 0.98% of peak. That comparison flags overlap as a plausible contributor. The gradient experiment shares the force estimator with the pair run and is retrospective. Two spacings and a finer-grid pair at a different distance support a lattice-mismatch explanation, with continuum convergence still open.
- Revision 1 addresses the pre-run review’s sign, cut weighting, overlap and baseline controls, and separates shape from normalization. The final implementation validates the Poisson part on the scored force stencils and measures the DK remainder sensitivities separately. The periodic extrapolation is a check of the Poisson part alone. The largest Poisson-only substitution effect, including recalibration of the charge, is 0.0851%. This exceeds the anticipated 0.01% but is small compared with either the amplitude deficit or the scoring tolerance. The test has insufficient precision to distinguish these field laws. The force scale in knot units uses the declared coupling.
- The solver records a normalized fixed-point update. This is a Green-operator-preconditioned residual and does not bound the original equation’s charge-normalized max residual by the same number. The dense check uses the same Green operator on a toy source. The measured force change under tightening is the direct control for the reported force. The plan and calibration log disclose the Stage 1 print failure after the artifacts were written, the conversion of check flags to booleans, and the revised sign-test threshold and stencil. I used the committed numbers and did not observe the original runs.
- The scorer computes the P5 window flag but builds its fit from all full-strength scored rows and does not apply the window flag or P1/P2 gates to the verdicts. This does not change the present outcome because every expected pair is present, in the forecast window, resolved, and passes the controls. A partial or failed-control rerun would require checking those gates explicitly. In the measurement code the unscored floor uses a displaced single knot and the half-box cut, whereas the plan describes a centered knot. Its transverse translation and reversed summation test numerical repeatability for that manufactured setup. The scored results also survive using the plan’s 10⁻¹³ fallback floor.
- The run note’s summary of the timestep and uncertainty bounds is slightly tight. The reconstructed maxima are 2.53 × 10⁻⁶ for relative timestep change and 0.162% for uncertainty divided by measured pull. The classification is unaffected.

The archived evidence supports an initial, approximately inverse-square lapse-induced pull for the tested static product states and rays. The registered isolated active-charge amplitude prediction fails. The passive-charge explanation is quantitatively consistent with the measurements at the tested spacings and remains a post hoc diagnosis.

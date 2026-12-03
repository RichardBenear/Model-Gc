# Independent review of GC93 — a successful 3D response forecast and a failed attraction test

**Verdict.** Accept the prospective energy and displacement forecasts within the registered precision gates. Reject the prediction of attraction in every direction. For the mediated component of the interaction between equal compact mass defects, increasing separation lowered the energy along the cube axis and body diagonal and raised it along the face diagonal. The frozen forecast predicted all three signs. This validates the static response calculation for these sources while exposing a physical limitation of the bare defect as a gravity source. [Frozen plan](../spec/EX-GC93_plan.md) · [Result note](../results/EX-GC93/EX-GC93_note.md)

## Verification

I reviewed revision `bdb4c1b`. The calibration file in commit `0eb65f6` precedes the pair records and is unchanged in the final revision. I rebuilt the 3D response by transforming the empty-sea Hessian column, excluding the uniform mode and weighting the inverse kernel by the squared Fourier amplitude of the isolated source charge. I independently formed the measured connected energy from the archived relaxation differences, and the displacement energies directly from neighbouring pair differences. This checks prediction and scoring using the simulation's saved inputs. It is not an independent sea simulation. [Calibration](../results/EX-GC93/EX-GC93_calibration.json) · [Pair measurements](../results/EX-GC93/EX-GC93_results.json)

| Periodic cube | Defect strength | Worst energy error, registered separations | Worst displacement-energy error, all proposed steps | Steps eligible for amplitude scoring |
|---|---:|---:|---:|---:|
| 8³ | 0.10 | 1.65% | 1.70% | 5 of 5 |
| 8³ | 0.05 | 0.82% | 0.84% | 4 of 5 |
| 10³ | 0.10 | 1.66% | 1.69% | 5 of 6 |

All 14 eligible force amplitudes pass. All 16 signs match the forecast: **six attractive face-diagonal steps, seven repulsive axial steps and three repulsive body-diagonal steps**. Here force means the energy difference for a displacement along that direction. Divide by the step length (1, √2 or √3) before comparing directional force magnitudes. The sign conclusions are unaffected. Fixed-rate sea exchange is subtracted and can be much larger than the mediated energy at short distances. A reversal of this component alone does not establish repulsion of freely moving bodies.

## Why a positive vacuum stiffness did not guarantee attraction

A positive Hessian on the nonuniform modes ensures that a weak field distortion costs energy in the empty vacuum. It does not fix how the cross-energy of two translated, sign-changing charge distributions varies from one lattice position to the next. An insertion anchored at one vertex affects eight cells, and its measured lapse charge has substantial positive and negative parts. I obtain |Σq|/Σ|q| between **1.86% and 2.48%** across the three runs. “Point defect” describes where the mass change is imposed; the gravitational source in the forecast is its entire induced charge profile.

I performed two additional, unscored substitutions on the archived grids:

- **Keep the full 3D kernel and each box, but put the measured net charge at one vertex.** All 16 forecast steps become attractive. Periodic images and the vacuum kernel, together with a simple monopole, do not reproduce the observed reversals.
- **Keep the measured charge profile and box, but use the periodic lattice Poisson kernel with GC90's stiffness.** All 16 signs match the measurements again, although the energy magnitudes can miss badly, as the result note records. For these points, the charge pattern suffices to explain the directional signs even with the simpler propagator. The detailed finite-wavelength vacuum response earns its keep in predicting the amplitudes.

These are diagnostics using the same finite boxes, not new measurements with physically altered sources. They give a concrete reason to test the source construction before attributing the reversals to a new law of gravity.

## Qualifications to carry forward

- **P2 failed in both boxes.** The note correctly drops two amplitudes under the frozen rule. The driver's machine-readable P5 mask instead uses |F_pred| < 3ε_F, while a failed P2 requires dropping amplitudes at |F_pred| ≤ 30ε_F. Correct the archived scoring logic or attach a corrected mask so downstream readers recover the 14 eligible points. Both excluded signs clear the separate sign threshold; the 10³ outermost axial step clears it narrowly at 3.2ε_F. Other axial and body reversals are hundreds of floors above zero. The conclusion does not rest on the borderline point. [Scoring implementation](../src/exgc93.py)
- **No isolated inverse-square test was completed.** The plan proposed an image-corrected reading. The driver stores the isolated continuum expression −Q²/(4πKr) and compares the periodic, mean-zero energy directly with it. It does not perform the proposed periodic-to-infinite lattice correction. Thus the quoted disagreement is a mismatch to a bare reference, not a measured deviation from an isolated force law. The scale 1/m characterizes the matter sector here; GC93 did not measure an exponential screening length for the lapse. P8 is unresolved, and P9's box comparison has little discriminatory power at most separations.
- The larger-box calculations exceeded the original cost estimate. The work stopped, the PI increased the cap, and the reported 3.05 core-hours stayed below the revised 3.5 core-hour ceiling. The saved calibration survived the restart.

## Recommended next test

**First test whether an independently specified, smoother mass source enters a regime dominated by its net charge.** At the same matter mass and cell rule, freeze a symmetric extended defect, calibrate its charge in isolation, and compare four prospective forecasts: the measured charge and a monopole of the same net charge, each with the full periodic kernel and with its Poisson approximation. Use the existing bare defect as a control. Compare energy differences on matched physical distance shells where possible, including axial, face- and body-diagonal orientations. State a numerical criterion in advance for agreement of the profile and monopole force predictions, image contamination and resolution. Smoothing alone does not ensure those conditions.

Screen candidate box sizes and separations with the isolated charges and kernel before spending on exact pair relaxations. If the accessible boxes offer no resolved, monopole-dominated window, report that limitation and increase the volume with a solver benchmarked against the existing small boxes. A polynomial approximation to the occupied-state projector would need a quantified truncation error on the tiny connected force. Once such a window exists, freeze the forecasts and measure the pair forces there. That would distinguish a near-source pattern from a surviving directional failure at long range. GC93 itself establishes predictive 3D static response, not a gravitational inverse-square interaction between particles.

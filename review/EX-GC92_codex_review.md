# Independent review of GC92 — the held-out planar force prediction passes

**Verdict.** Accept the revised P4–P6 result and close the equal-defect planar benchmark. With the charge of one isolated defect calibrated at its actual strength, the previously measured Dirac–Kähler (DK) vacuum response predicts the change in mediated energy when two identical planes move one site apart. All 72 force differences had the attractive sign and met their frozen amplitude tolerances. The result holds for both cell-rate prescriptions at three strengths below the GC91 range. This is a static energy measurement in a shared numerical model. [Plan and Revision 1](../spec/EX-GC92_plan.md) · [Results note](../results/EX-GC92/EX-GC92_note.md)

## Independent reconstruction

I checked repository revision `719c97c`. Git records the calibration at `1446996` before the pair-results commit `2fc8fd3`; the calibration file is identical in the two revisions. It contains the charge profiles, kernels, predictions, allowances and exclusions. GC90 supplied the geometric-rule kernel and GC91 supplied the completed arithmetic-rule kernel. GC92 used the DK sea alone, so the scalar contribution in GC90's mixture is absent. [Frozen calibration](../results/EX-GC92/EX-GC92_calibration.json) · [Archived pair and single-defect energies](../results/EX-GC92/EX-GC92_results.json)

I constructed the 32-plane stiffness matrix from the stored mode curvatures with the transverse area factor, projected out the mean charge, and solved the real linear system for the field of an isolated defect. Translating the calibrated charge through that field gives the energy predictions. For the measurements I reconstructed the mediated energy by subtracting twice the single-plane relaxation energy from the pair relaxation energy. The one-site force uses only the difference of neighboring pair relaxation energies; the single-plane terms cancel. This recomputation shares the archived numerical inputs and uses neither scoring routine. It is independent analysis of the run, not a second simulation.

| Strength of each plane | Geometric rule: worst energy error | Geometric: worst force error | Arithmetic rule: worst energy error | Arithmetic: worst force error |
|---:|---:|---:|---:|---:|
| 0.03 | 0.695% | 0.745% | 0.569% | 0.644% |
| 0.02 | 0.499% | 0.518% | 0.422% | 0.452% |
| 0.01 | 0.260% | 0.267% | 0.235% | 0.241% |

Energy errors cover separations 4–16 and force errors cover 4–15. At the weakest, most distant geometric-rule point, the measured force was 207 times the calibrated force floor. No point needed exclusion. The archived effective force allowances range from **1.80% to 8.79%**; the results note gives 1.5% as the lower end, which is only the relative term in the tolerance formula. All achieved errors were below 0.75%, including where the allowance was broadest.

## What changed since GC91

GC91 found the attractive sign but missed its registered quantitative prediction by extrapolating a nonlinear source charge. GC92 measured the weak-limit plane sum as −5.5590579, consistent with the exact value −5.5590577. Even at strength 0.01 the measured charge per strength was about −5.818. Calibrating at the strength actually used preserves the spatial charge profile that enters the interaction; the uniform charge mode itself is removed from the force solve. The calibration requires only an isolated plane. The observable being predicted requires both planes together. That separation makes this a meaningful prospective test. [GC91 review](EX-GC91_codex_review.md)

The largest rate change across the relaxed GC92 records was only 0.000361 in magnitude (rounded upward). The result establishes the weak-field response of the chosen sea to externally imposed mass defects. It supports the relative strength of the two prescriptions as well: at separation 16 the arithmetic interaction is about 1.965 times the geometric one, against a predicted 1.966. Small deviations from linear field response remain visible. P8 supports the registered residual trend for the arithmetic rule; the geometric residual was too small to classify under its frozen threshold.

## Numerical qualification and physical scope

The projected-gradient, mean-rate, restart and exchange gates passed. The restart energy difference was close to its tolerance. The additional requirement that the two ways of accounting for the force agree within 5.1 × 10⁻¹¹ **failed**, with a worst discrepancy of about 2.4 × 10⁻¹⁰. The alternative first sums extensive energies and then subtracts them; its roundoff differs from that of the registered block-wise differences. I also rescored the forces using the saved extensive totals. The largest discrepancy from prediction on that route used less than 42% of its point's allowed error. The failed accounting check therefore survives as a precision caveat without changing the primary verdict. The empirical floor is specific to the tested implementation and geometry. [Measurement and scoring code](../src/exgc92.py)

The force is an energy difference for externally positioned defects, after removing the interaction already present at fixed firing rate. A positive difference means separating the planes costs mediated energy. There was no acceleration measurement. Planar sources excite only axial modes; an isolated three-dimensional potential or inverse-square force cannot be inferred from the planar distance dependence. As a diagnostic, substituting the archived geometric long-wave stiffness prediction for its full kernel still gives worst force errors of about 0.747%, 0.517% and 0.264%. Thus this benchmark also has limited power to distinguish the detailed finite-wavevector kernel from its leading gradient term.

## Recommended next experiment

**Move to compact 3D sources, with periodic geometry built into the forecast.** Start with one mass and one frozen cell rule. Calibrate each isolated source's spatial charge in 3D, constrain the mean rate, and predict the interaction from independently determined field response before evaluating pair energies. For an extended source use the convolution of the measured charge profiles with the periodic Green function. Use the periodic Poisson prediction with the GC90 stiffness as a separately declared long-distance comparator. The planar axial kernel alone does not determine the full 3D response.

Freeze several separations and more than one direction; include a second box size or an explicit image correction. Choose a regime where source width is smaller than separation and periodic images are quantifiably small if claiming an inverse-square law. Report direct fixed-rate exchange alongside the mediated force and validate precision for the smaller 3D signals. A pass would connect the vacuum response to a spatial force law for localized defects. Mobile excitations or bound knots, with independently determined charges and inertial response, remain the subsequent test.

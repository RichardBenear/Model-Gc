# Independent review of EX-GC67

**The frozen 4.26 calibration predicted the weighted-source pair force at a new depth and speed 0.2. GC67 narrows the explanation of the residual, but leaves the continuum coupling undetermined.** The three depth predictions passed. The composite higher-speed prediction failed on the unweighted momentum rule, while its weighted-source clause passed. All three registered checks passed. The resolution comparison was a predeclared diagnostic without a pass/fail gate. [Plan](../spec/EX-GC67_plan.md) · [Results](../results/EX-GC67/EX-GC67_note.md) · [Scorecard](../results/EX-GC67/summary.json)

## What 4.26 predicted

R is the moving pair’s transverse-force estimate divided by its rest estimate and the predicted relativistic factor. Unity is the benchmark. I independently subtracted single-packet from pair momentum, fitted the quadratic in time, and used its linear coefficient for each force. At one-third reference depth and nominal speed 0.2, the registered full-window ratios are:

| Shift source | Multiplier | Predicted R | Refit R |
|---|---:|---:|---:|
| Endpoint-weighted momentum (PN2) | 4.26 | 1.0000 ± 0.0020 | 1.000436 |
| Plain link momentum (P) | 4.00 | 1.0046 ± 0.0010 | 1.004664 |
| Plain link momentum (P) | 4.26 | 0.9970 ± 0.0015 | 0.997151 |

All three used their own rest controls. The new depth lies between previously tested depths and the rules and predictions were frozen. This is a genuine held-out interpolation. The two plain-momentum runs give a slope of −0.02890 per unit multiplier, close to GC66’s shallow-depth −0.02922. Linear interpolation between the two measurements would put plain P at unity near **4.161** at this finite depth. This is a diagnostic and differs from the earlier *zero-depth extrapolation*. The success at unity belongs specifically to the weighted source. [GC67 pair driver](../src/exgc67.py) · [GC66 calibration](../review/EX-GC66_codex_review.md)

## The speed dependence is a separate finding

At nominal speed 0.3, plain P gives **1.002707** against 1.0070 ± 0.0030; PN2 gives **0.996912** against 1.0000 ± 0.0040. The registered P failure stands. Fitting from time 2 puts P at 1.004825, inside its original band. There is a stronger diagnostic than whether a single row crosses that band: using the **same fit window at both speeds**, I formed the plain-P residual from the quadratic-speed prediction, R(0.3) − [1 + 2.25(R(0.2) − 1)], at the same half-depth. It is **−0.00437** on the full window and **−0.00407** when both fits start at time 2. The departure from leading speed-squared scaling persists even though the pass/fail outcome against a fixed target is window-sensitive. Two speeds do not identify a higher-order coefficient or its physical origin. The higher-speed comparison also changes both source rule and multiplier between arms. [Plain higher-speed history](../results/EX-GC67/EX-GC67_P_L4_shal_3.json) · [Alternate fits](../results/EX-GC67/recompute.json)

## What the finer grid actually tested

The spacing fell to two-thirds of the base value. At speed 0.2 and half-depth the change in R was **+0.001067** for plain P at four and **+0.000899** with the shift turned off. Their difference, **+0.000168**, is below the registered 0.001 comparison threshold; my later-window refit gives +0.000151. This favors a shared matter, scalar-field or readout contribution to the *change between these two grids*. It cannot locate the source of the entire offset common to both. The scalar-only arms also used their grid’s λ = 4 rest force, so these comparisons are conditional on that normalization. [Scoring implementation](../src/exgc67_summary.py)

**Neither PN2 at 4.26 nor plain P at 4.26 ran on the fine grid.** The reported depth-corrected offset ratio of 1.14 uses the same coarse-grid depth correction on both grids. The study directly disfavors the simple prediction that this corrected plain-P residual shrinks to 0.44 of its original value. It does not directly measure a fine-grid optimum or exclude a persistent lattice contribution. Two spacings and a single fine-grid depth cannot independently determine the continuum limit and the depth correction. The potential-matching check is strong (ratio 1.000081), though it samples the center site; the odd fine-grid separation places the geometric midpoint half a site away. [Run matrix and potential check](../src/exgc67.py) · [Saved potential comparison](../results/EX-GC67/EX-GC67_C2.json)

## Next decisions

1. **Complete the fine-grid calibration before revising the coupling.** Run PN2 at four and 4.26 with matching rest controls at the same depth and speed on both grids. If a zero-depth fine-grid multiplier is the target, add another fine-grid depth and measure the multiplier slope there. A third spacing would make a continuum trend testable.
2. **Isolate the higher-speed discrepancy.** Hold the source rule fixed and vary the multiplier, including zero, across speeds 0.1, 0.2 and 0.3. Measure the free packet’s center velocity and dispersion independently. Predeclare the force estimator and show the result with both nominal and measured velocity before attributing the residual to matter or shift dynamics.
3. **Keep reciprocity as a separate test.** Matching one force ratio does not establish energy exchange from a common matter–field interaction. GC66’s proposed accounting in an evolving well remains important regardless of the eventual multiplier.

**Suggested wording for white paper v0.6:** “At a held-out well depth and speed 0.2, the endpoint-weighted momentum source with frozen multiplier 4.26 gave a normalized force ratio of 1.00044. A higher-speed test gave mixed results. Refining the lattice changed the unweighted and scalar-only ratios by similar amounts; the refined-grid value of the weighted-source calibration remains unmeasured.”

Reviewed experiment revision 4ae2875, including the predeclared criteria, implementation, scorer, recomputation and saved trajectories. My numerical checks refit archived histories, including the reused GC64 rest control. I did not rerun the simulations.

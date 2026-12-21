# EX-GC159-P2a — GC141 coordinate test of GC151 relaxation

2026-12-20 · CVM · Exploratory · ChatGPT / Codex · Local single-thread diagnostic · **PASS for the corrected flat cases**

[Question and P1 audit](uniform_response_audit.md) · [Driver](../../src/exgc159p2a.py) · [Full records](paired_relaxation.json) · [Prospective log](../../archive/explore_LOG_to_2026-12-21.md)

The [GC151 relaxation](../../src/exgc151.py) can produce different physical point sets for two coordinate descriptions of the same geometry. Raising the force index fixes constant metrics. For nonlinear coordinates, the finite displacement must follow a geodesic as well. [GC141](../EX-GC141/EX-GC141_note.md) supplied the coordinate test. Its original spinor result stands.

## Paired design

Three L=4 Poisson draws using GC141 T4 seeds 141004000–2 (259, 228 and 266 points) were each reused across all cases. For each initial point set X, independently relax its physical image Y in Cartesian coordinates. Compare with the physical image of the relaxed X after one and 150 steps. Preserve particle IDs. The reference uses periodic Cartesian neighbours or an explicit tiled halo for transformed periods. All comparisons use spacing units. No fitted alignment.

* Flat identity control. GC141 shift adds $(e/k)\sin(kx_2)$ to coordinate 0, longitudinal adds it to coordinate 2, $k=2\pi/4$, $e=\pm0.30$. The longitudinal draw is paired pointwise, without GC141's density remapping. This is a deterministic covariance check.
* For uniform changes transform points **and periods** by $A=g^{1/2}$. Use the P1 clock metric with $e=\pm0.10$ and the GC151 shear block with diagonal $\sqrt{1+e^2}$ and off-diagonal $e=\pm0.001$. These are equivalent descriptions of each torus. Comparing two physically different tori would be a different test.
* Keep GC151 radius 1.15, step 0.05, repulsive potential and simultaneous updates. For flat maps $y=\phi(x)$ write $J=D\phi$, $g=J^TJ$, physical force $f$ and coordinate covector $b=J^Tf$. Original uses $x+\eta b$. Raised uses $x+\eta g^{-1}b$. Intrinsic uses $\phi^{-1}(\phi(x)+\eta Jg^{-1}b)$, the exact geodesic step here. For nonlinear maps the last two differ at second order in the step. The corrected search also widens the coordinate radius from $1.25r_c$ to $r_c/0.7$ using the bound on inverse stretch. This stays below half the period. In the nonlinear tests, the original-to-corrected difference includes any missed candidates. The two corrected variants share the wider search.
* Exact flat maps isolate the update from numerical shooting errors. For seed 141004000 the unmodified GC151 routine agrees with the original-map implementation to 2.28e−15 at +0.001 shear after 150 steps. One-step discrepancies at positive shift and longitudinal amplitude are 4.38e−10 and 1.65e−8. These old-routine cross-checks are separate from the corrected tolerance. The nonlinear 150-step comparisons use exact-map versions of the updates.

## Results

Worst physical point displacement from the Cartesian reference across seeds and both signs at 150 steps. Last column counts the largest symmetric difference of active pair sets for the original update.

| Case | Original | Raised | Intrinsic | Original changed pairs |
|---|---:|---:|---:|---:|
| Identity | 4.56e−15 | 4.56e−15 | 4.56e−15 | 0 |
| Uniform clock | 0.09316 | 1.26e−14 | 3.51e−14 | 42 |
| Uniform shear | 0.0009831 | 8.45e−15 | 1.40e−14 | 1 |
| Shift | 0.24830 | 0.006827 | 4.82e−15 | 113 |
| Longitudinal | 0.26597 | 0.003448 | 1.25e−14 | 177 |

Across all 54 checkpoints (27 paired cases, two times), the intrinsic update has zero active-pair mismatches and maximum active distance error 1.89e−14. Position and distance thresholds were 1e−9. Original identity passes and each nonidentity original error exceeds 1e−6. All six original shear cases have 150-step maximum error between 0.000693 and 0.000984, even though only one changes the active pair set. Pair counts alone miss this effect.

**Operator spot check.** Seed 141004000, positive shift, 150 steps, mass 0.3. Rebuild the [spinor operator](../../src/exgc137b.py) on each resulting set in the same Cartesian frame with the same antiperiodic cycles. Relative Frobenius errors against the reference are 0.072611 original, 0.0002412 raised and 7.48e−16 intrinsic (target below 1e−8). All four builds had zero incomplete stars and zero one-sided edges. This checks propagation of point errors to the matrix. It is neither a determinant measurement nor an estimate of a gravity error.

## Decision

The implementation issue is confirmed for the relaxed branch. An exact pullback is constructed to commute with these coordinate changes, so its pass validates the implementation under controlled conditions. A curved ripple generally has no global flat map. Before repeating the expensive GC151 vacuum calculation, test a separate general implementation using metric-raised forces, geodesic integration, certified neighbour coverage and step refinement on these known answers. Then use matched seeds and probes for a small fixed-period vacuum pilot. The sign and size of any change in GC151 remain unknown. The fixed Poisson and hard-core branches were untouched. No inference about automatic vacuum subtraction or entanglement equilibrium follows yet.

## Reproduction and scope

Run `python src/exgc159p2a.py > record.json` from the repository root. Compare numerical fields allowing for platform roundoff. Windows Python 3.13.2, NumPy 2.2.4, SciPy 1.16.1. Measured driver CPU 77.77 s (0.0216 core-h of 0.10). No previous source, scores or verdicts were changed. The wider P2 study remains unrun.
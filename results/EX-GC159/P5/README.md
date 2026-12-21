# EX-GC159-P5 — Spatial averaging and separated shear bands

2026-12-20 · CVM · Exploratory · ChatGPT / Codex · [Prospective log](../../../archive/explore_LOG_to_2026-12-21.md) · [P4](../P4/README.md)

**Averaging smooths position dependence and preserves each finite box's uniform component.** The response to a nonuniform deformation is sensitive to how the reconstructed volumes enter the mass term. Interactions across a positive gap vary in sign. No conclusion about bulk cancellation, a gravity coefficient or a universal range law follows.

![Uniform coupling and gap tests](averaging.svg)

## Fixed-width protocol

Use the first four L4 and three L5 input sets of P4, the corrected 150-sweep update, the same volume-preserving shear metric, fixed periods, four masses and signed weights. Each geometry is relaxed from the same initial events for that seed. Compute dense log determinants, without trace probes. The bands are planar, localized along one axis only. Width 1.5 and translation step 0.5 are in mean spacing units. Each set has M=2L band centers. The 62 positions are correlated observations in **seven** independent arrangements.

For distance t from the band's leading edge modulo L, use zero outside [0,1.5] and inside use

$$
b(t)=\frac{32\sin^6 x}{30-3\cos(6x)}, \quad x=\pi t/1.5.
$$

The three overlapping translates sum to one by the Fourier expansion of the sixth power. This normalization and the number of locations were design choices. They give a useful check on the mixed derivative. For the uniform field u and the Hessian H of the signed log determinant define $C_j=H(u,b_j)$, $B_j=H(b_j,b_j)$ and $U=H(u,u)$. Use centered second differences and four-sign mixed differences at ±0.001 as in P4. Because $\sum_j b_j=u$,

$$
\frac{1}{M}\sum_j C_j=\frac{U}{M}.
$$

This full average is constrained by the experiment. The absolute discrepancy in the **sum** was at most 0.000585 for L4 and 0.00780 for L5. The latter is relevant to precision on small effects. No uniform reference has been subtracted to compute C.

## Spatial averaging within one realization

Average consecutive responses over every cyclic starting position. Take root mean square over these windows and sets within each size, so that opposite signs in different boxes do not cancel. The centered column removes the individual set's measured mean solely to describe positional fluctuations.

| Locations | L4 raw RMS | L4 centered | L5 raw RMS | L5 centered |
|---|---:|---:|---:|---:|
| 1 | 0.1588 | 0.1439 | 0.2973 | 0.2934 |
| 2 | 0.1233 | 0.1034 | 0.2408 | 0.2360 |
| 4 | 0.0918 | 0.0626 | 0.1563 | 0.1487 |
| All (8 or 10) | 0.0671 | 0 by definition | 0.0480 | 0 by definition |

Averaging four adjacent locations reduced raw RMS by 42% and 47%. The full averages were 58% and 84% smaller than a single-location RMS. The centered fluctuations vanish at full coverage by definition. The remaining response depends on the box. These results describe averages of local measurements, not simulations of successively larger geodesic balls.

As a post hoc check, a random m-position subset without replacement has expected centered mean square equal to the single-position value times $(M-m)/(m(M-1))$. The adjacent four-position RMS was 1.15 and 1.24 times the corresponding random-subset RMS. Nearby samples carry some redundant information, consistent with overlapping profiles. The means of windows are not independent statistical replicates.

## Does a nonuniform signal survive?

Use the diagnostic $J_j=H(b_j-u/M,b_j-u/M)=B_j-2C_j/M+U/M^2$. This removes the spatial mean of the **input** analytically. It is a response to a mean-free perturbation, not a unique curvature estimator. It retains local shear stiffness, finite-period and lattice effects. Averaging J over locations differs from evaluating H on the average mean-free profile, which is identically zero.

| Spatial mean across sets ± SE | L4 | L5 |
|---|---:|---:|
| Original mass volumes, J | +0.0462 ± 0.0263 | +0.0435 ± 0.0068 |
| Rescaled mass volumes, J | −0.2637 ± 0.0340 | −0.5581 ± 0.0215 |

The sensitivity arm multiplies the mass-cell volumes by $s=L^4/\sum V_i$ while keeping link weights, transport and positions fixed. The same two prescriptions give similar full averages of C. Their J means have opposite signs. The largest reconstructed volume discrepancy was only 2.29 parts per million, but the second difference divides by a strain squared of one part per million.

**Post hoc explanation.** Estimate the derivative of the signed log determinant with respect to s separately per realization by the median of the finite slopes on uniform-plus-band configurations with $|s-1|>10^{-8}$. Multiply by the measured second difference of s on the separate band-only configurations. This predicts the mean change in B, without fitting to B.

| Mean change in B | Predicted from mass rescaling | Measured |
|---|---:|---:|
| L4 | −0.309858 | −0.309864 |
| L5 | −0.601583 | −0.601591 |

This is a first-order sensitivity calculation on the same geometries. It explains why the two prescriptions differ and cannot select the physically correct one. Normalizing the mass weights alone also introduces a global dependence. The sign of a gravity response cannot be inferred from this comparison.

## Separated bands

Place one center at zero and the other at 2.0 or 2.5. The quoted gap is the shortest distance between the two supports on the reference torus. Entries are mixed derivatives averaged across independent arrangements, with approximate 95% Student t intervals. No touching support remains.

| L | Gap | Mean | Approximate interval | RMS |
|---|---:|---:|---:|---:|
| 4 | 0.5 | +0.00401 | [−0.00502, +0.01305] | 0.00635 |
| 5 | 0.5 | −0.00522 | [−0.02490, +0.01446] | 0.00831 |
| 5 | 1.0 | −0.00118 | [−0.01063, +0.00827] | 0.00332 |

At L5 all three absolute responses fell at the wider gap, and pooled RMS fell by 60%. Rescaled RMS also fell (0.01036 to 0.00431). There are only three arrangements, the second band changes location as well as distance, and links can span these short gaps. A universal interaction, nonlocal mechanism or decay length is unresolved.

## Controls, records and decision

L4 seed 0 had separate half-strain and doubled-integration checks on two opposite positions. The gap response changed by +0.0000114 and +0.0000010 respectively. The largest mixed uniform-band changes were 0.000944 and 0.0000056. Short geodesic checks against GC139 agreed within 3.6e−10. The solver accepted no incomplete stars. Up to five one-sided edges appeared in a build. Small gaps and very narrow bands remain susceptible to mesh artifacts. There was no independent large-volume or finer-spacing test.

**Recommendation.** Audit how counting determines the mass and link measures together before more volume sweeps. Derive their change from a common discrete measure and test a constant-field identity and volume reconstruction on the saved geometries. Preserve both existing prescriptions as controls. Choosing the one with the preferred sign would bake the desired answer into the model.

[Location table](locations.csv) · [Per-set responses](responses.json) · [Summary](summary.json) · [Diagnostic arithmetic](diagnostics.json) · [All determinant records](records.json) · [CPU ledger](p5_ledger.json)

From an empty output directory run [driver](../../../src/exgc159p5.py) with argument run, then [scorer](../../../src/exgc159p5_score.py) and [diagnostics](../../../src/exgc159p5_diagnostics.py) using Python. To rescore only, use the archived records in this folder. The final batch ran all nine jobs, including two validation repeats, covering 471 metric configurations. Recorded workers used 4,934 CPU seconds, conservative ledger 4,961.375 seconds (1.38 of 2 local core-hours). No workers remain in the ledger. No changes to prior scores. PI closure pending.

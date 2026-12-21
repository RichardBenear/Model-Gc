# EX-GC163A | Physical shear changes cell shape with or without neighbour changes

21 December 2026 · Codex · Exploratory geometry only · [Prospective protocol](PLAN.md) · [Measurements](results.json)

**Static shape response resolved under the local protocol.** In all six L=4 samples, relaxing the points increased the typical response of individual Voronoi cells to imposed shear. The increase persisted among cells with unchanged incident facets. The signed response along the applied shear was consistent with zero across samples. Neither a vacuum coupling nor a physical time evolution was tested.

## Measurements

Six independent 4D [GC159-P2d](https://github.com/RichardBenear/Model-Gc/blob/main/results/EX-GC159/P2d/README.md) draws, seeds 0–5, with 257, 246, 289, 246, 268 and 287 events. Each seed contributes one observation per arm. The entries are means across seeds. The last column gives the paired difference and individual two-sided 95% Student interval with five degrees of freedom. These small-sample intervals assume approximately normal independent seed differences. The stable subsets are defined separately in the two arms.

| Quantity | Fixed | Relaxed | Relaxed minus fixed [95% interval] |
|---|---:|---:|---:|
| RMS shape derivative | 0.16880 | 0.21266 | +0.04385 [0.03823, 0.04947] |
| Same neighbours | 0.16907 | 0.21258 | +0.04351 [0.03713, 0.04989] |
| Changed neighbours | 0.16370 | 0.21899 | +0.05529 [0.03104, 0.07954] |
| Cells changing neighbours (%) | 5.60 | 5.47 | −0.13 [−3.93, 3.67] percentage points |
| Mean signed 01 derivative | −0.00010 | −0.00073 | −0.00063 [−0.00457, 0.00330] |
| Mean unsheared neighbour mismatch | 0.07360 | 0.02572 | −0.04788 [−0.05055, −0.04521] |
| RMS derivative of local mismatch | 0.08490 | 0.03757 | −0.04733 [−0.06966, −0.02500] |

The 26.0% increase is the ratio of the two all-cell means minus one. It is a sensitivity per unit shear. At e=0.001 the corresponding first-order RMS changes are about 0.000169 and 0.000213. The signed 01 intervals are [−0.00426, 0.00406] and [−0.00541, 0.00394]. RMS includes all tensor components and measures local magnitude. The signed component tests net alignment. Neither establishes an exact cancellation symmetry.

Relaxation already reduces baseline mismatch by 65%. A smaller mismatch derivative does not by itself establish coherent motion. The neighbour list used for this secondary statistic can change between strains. The median minimum normalized eigenvalue gap averaged 0.0400 and 0.0223 respectively. No cells were selected by gap or assigned oriented axes.

## Construction and validation

* Preserve coordinate periods. In the 01 block use the GC151 metric with diagonals sqrt(1+e²) and off-diagonal e. Map both the points and periods into Cartesian space using its positive square root. For each e = 0, ±0.001 independently start from the same seed. Fixed retains the coordinates. Relaxed takes 150 simultaneous raised-gradient steps of size 0.05 for the GC151 finite-range pair cost (range 1.15). No physical time is assigned. The comparison changes both the equilibrium preparation and its response to imposed shear. It does not isolate those effects.
* Rebuild the exact flat periodic cell from the inequalities r·v ≤ |r|²/2 using a polar hull, where r is an image displacement. Require the nearest omitted distance to exceed twice the largest cell radius, including the omitted image bound. Check reciprocal facet neighbours, tracking periodic offsets relative to unwrapped point IDs. A stable cell has identical incident sets in all three endpoint reconstructions. This cannot rule out intervening flips. Mean numbers of differing undirected facets between opposite shears were 7.50 and 7.33 per sample, versus 1.67 and 2.83 differing cutoff pairs.
* Cone each triangulated boundary facet to the site. For a 4-simplex with four nonzero vertices v and sum p, the first moment per volume is p/5 and the raw second moment is (ppᵀ + Σ vvᵀ)/30. Volume-average these, subtract the centroid outer product to obtain Q, and set S = Q/tr(Q) − I/4. Use the Frobenius norm of the centered derivative. Mismatch is the mean squared Frobenius difference to facet neighbours in common physical axes.
* Rectangular control maximum relative error 7.3e−16. The production baseline and full-step boxes conserved total volume to relative error ≤4.5e−16. Seed 0 shift and longitudinal pullbacks at +0.30, fixed and relaxed, retained adjacency and active pairs. Maximum tensor, relative volume and eigenvalue errors were 6.20e−15, 3.78e−15 and 3.82e−15. These exact chart maps with a rotated Cartesian basis check representation and periodicity. They do not exercise general curved-metric shooting.
* Worst-case RMS floor 6.20e−10. Halving e on seed 0 shifted the all-cell RMS by relative fractions 7.36e−7 fixed and 2.82e−6 relaxed. Both arms passed the 5% sensitivity check. All stable and all-cell responses cleared the floor.
* Supplementary [volume check](volume_check.json) used a Cholesky embedding and direct half-space intersection, sharing the point update and Qhull library. All 18 relaxed per-box minimum volumes reproduced the archived P2d minima within 1.23e−15. This checks reconstruction and seed matching, without independently verifying every tensor.

## Scope and decision

[GC133D](https://github.com/RichardBenear/Model-Gc/blob/main/results/EX-GC133/stageD/EX-GC133D_note.md) and [GC133E](https://github.com/RichardBenear/Model-Gc/blob/main/results/EX-GC133/stageE/EX-GC133E_note.md) separated random and regular shear responses by 16.0–17.7 and 13.6 standard errors respectively in the off-diagonal tests. This strengthens GC162's evidence for suppression of a mass-like term in the fixed, regulated Hodge models. The result does not transfer automatically to relaxed spinors.

[GC153](https://github.com/RichardBenear/Model-Gc/blob/main/results/EX-GC153/EX-GC153_note.md) showed strong odd-mass contamination in a ripple difference. The origin of P2d uniform scatter remains open. No regulator enters GC163A. Hold GC163B for a separate plan. First ask how much of the old uniform scatter survives paired ±m on matched draws. Retain even and odd terms separately, match trace probes, and distinguish shape effects from changing adjacency. Do not infer a coupling from a nonzero RMS alone. Hold topology and dynamics.

## Reproduction

Run [gc163a.py](gc163a.py) and then [volume_check.py](volume_check.py) with Python 3, NumPy 2.2.4 and SciPy 1.16.1 in a fresh folder. Each writes its own JSON. The latter embeds the archived minimum volumes in order 0, +e, −e. Statistics arrays are [mean, lower, upper]. Main CPU 81.50 s plus 26.45 s supplementary, about 0.030 local core-hours. No cloud runs. No prior verdict changed.

# EX-GC163B | Paired Wilson masses and uniform shear

21 December 2026 · Codex · Exploratory · [Frozen plan](PLAN.md) ([225d531](https://github.com/RichardBenear/Model-Gc/commit/225d5312d869cced7485a09271232ce23556a0f7)) · [Full records](records.json) · [Scores](summary.json)

**Both planned comparisons resolved on these six L4 boxes.** Averaging over opposite mass signs reduced the relaxed sample standard deviation by 97.1%. Relaxed points then gave a 10.4% lower mean total response than the fixed points. All six paired differences were negative. The result concerns an imposed uniform shear on small periodic boxes. It does not determine Newton's constant, a graviton mass or an intrinsic law coupling cell shape to gravity.

## What the pairing removed

For each draw and preparation compute the total second derivative of log absolute determinant using the GC159-P2d sign convention. Write U+ and U− for the weighted totals with all masses positive or all negative. The even part is their half sum and the odd part their half difference. The table uses the full matrix trace with centered operator differences. SD is the sample standard deviation across draws.

| Preparation | Mean U+ | SD U+ | SD odd | Mean even | SD even | SD even / SD U+ |
|---|---:|---:|---:|---:|---:|---:|
| Fixed | −0.10164 | 0.22387 | 0.22375 | 0.20806 | 0.01871 | 0.0836 |
| Relaxed | 0.13880 | 0.60110 | 0.60708 | 0.18649 | 0.01752 | 0.0291 |

The relaxed ratio is below 0.5 and ranges from 0.0228 to 0.0339 on omitting each draw in turn. The three-probe version gives 0.0559 relaxed and 0.1018 fixed. This supports the [GC153](../EX-GC153/EX-GC153_note.md) concern for **uniform** shear as well as the earlier ripple difference. Pairing algebraically removes the odd part. The percentage describes SD reduction, not a variance attribution or proof that all even lattice effects have gone away.

## What survived

| Seed | Events | Fixed even | Relaxed even | Relaxed minus fixed |
|---:|---:|---:|---:|---:|
| 0 | 257 | 0.217746 | 0.199141 | −0.018605 |
| 1 | 246 | 0.224910 | 0.209687 | −0.015223 |
| 2 | 289 | 0.181321 | 0.162500 | −0.018822 |
| 3 | 246 | 0.225420 | 0.193699 | −0.031721 |
| 4 | 268 | 0.209729 | 0.180630 | −0.029099 |
| 5 | 287 | 0.189236 | 0.173291 | −0.015945 |

The mean paired difference is **−0.02157**, individual 95% Student interval **[−0.02896, −0.01418]**, five degrees of freedom. Inference uses independent seeds and assumes approximately normal paired differences. The 10.4% compares the two means. Reusing the same initial events is essential. The separate arm intervals overlap.

[GC163A](../EX-GC163A/README.md) measured a 26% larger local RMS shape derivative after relaxation. Here the signed global even response decreases. Those two quantities need not scale together. The ordinary fixed arm begins with Poisson points. The relaxed arm changes both the zero-shear arrangement and how the points respond when shear is applied. The experiment has not isolated either mechanism.

## Local diagnostic

For each site sum its four spin diagonals of the trace expression below, combine masses and signs, then take the absolute value. Compare with the Frobenius norm of the site's centered shape derivative using Spearman ranks within each draw. Numbers are equal-weight means across six draws.

| Preparation | All sites | Stable sites | Sites with changed neighbours | Their share of absolute response |
|---|---:|---:|---:|---:|
| Fixed | −0.295 | −0.291 | 5.60% | 6.42% |
| Relaxed | −0.175 | −0.162 | 5.47% | 5.02% |

All twelve stable-site correlations are negative. Larger shape changes tended to coincide with smaller absolute diagonal contributions in this allocation. Stable means identical incident periodic facets at the three endpoints within one preparation. The inverse operator mixes distant sites. Rearranging a trace can change its local allocation. These exploratory correlations do not establish a local energy, causality or exclusion of nonlocal effects from neighbour changes.

## Methods and controls

Use the six [P2d](../EX-GC159/P2d/README.md) L4 draws. For each strain 0 and ±0.001 use fixed coordinates or rerun 150 corrected relaxation steps from the same initial draw. Use periodic geometry, antiperiodic spinors, GC147 Wilson operator and the GC151 volume-preserving 01 shear. Hold coordinate periods fixed. The physical torus changes shape. The four absolute masses are 0.3, 0.6, 0.9, 1.2 with respective weights 1, −2, 9/7, −2/7. No subtraction. The regulators remain part of this measurement.

For the zero-strain operator K, form B = inv(K) K' and C = inv(K) K'' from centered matrix differences. Evaluate Re Tr(C − B²) without stochastic sampling for the primary totals. For the secondary estimator evaluate the same expression on the archived spin-diluted phase probes with distance-one colouring. Apply the same probes across signs within an arm. Rebuild the shape tensors independently with GC163A.

| Check | Maximum error | Limit | Result |
|---|---:|---:|---|
| Relative box volume | 6.67e−16 | 1e−7 | Pass |
| GC163A RMS and changed fraction | 2.78e−17 | 1e−7 | Pass |
| All 18 relaxed positive P2d probe totals | 3.23e−7 | 1e−4 | Pass |
| Seed 0 direct log determinant vs trace, both signs, steps and arms | 5.57e−5 | 0.01 | Pass |
| Seed 0 change of even total at half strain | 1.83e−6 | 0.01 | No flag |

Every build had positive volumes, complete stars and reciprocal sides. Maximum per-cell volume discrepancy between the two geometry implementations was 1.89e−15. Direct differencing shares the operator builds. The half-step check covers one draw. No claim about the infinite-volume limit or other shear directions follows.

## Reproduction and next decision

Run [gc163b.py](gc163b.py) then [score.py](score.py) with Python from this directory in a disposable checkout. The scripts write records.json and summary.json. The driver also accepts source, GC163A and P2d directory paths in that order. The local run used the L4 subset of the archived records. The first staging attempt exited before any arm because its input file was absent. The complete run used one numerical thread, 458.33 process seconds (0.1273 local core-hours, below the 600-second start cutoff), Python 3.13.2, NumPy 2.2.4, SciPy 1.16.1, Numba 0.68.0. No cloud jobs. In the records, flavours are unweighted in increasing absolute mass order. Summary intervals are [mean, lower, upper]. No earlier verdicts changed. PI closure pending.

**Recommended control.** Relax once at zero shear and freeze those coordinates under both signs of shear. Compare this intermediate response with fixed Poisson points to measure the preparation difference, and with re-relaxed points to measure the effect of allowing motion at matched starting geometry. Retain the paired masses and exact traces. This control has not been run.

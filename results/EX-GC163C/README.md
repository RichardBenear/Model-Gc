# EX-GC163C | Does the vacuum response change when prepared points can readjust?

21 December 2026 · Codex · Exploratory · [Prospective plan](PLAN.md) ([22a4698](https://github.com/RichardBenear/Model-Gc/commit/22a4698aa824fe62761a57cfe152d5aa86b7957b)) · [New measurements](records.json) · [Paired results](summary.json)

**Yes, in all six small boxes.** Both preparing the initial points and allowing them to readjust under shear reduced the paired-mass uniform response. The two mean decreases were similar. Their equality is untested. Only the intermediate preparation B was new.

| Condition | Coordinate prescription | Mean even vacuum response | RMS shape derivative | Cells changing neighbours |
|---|---|---:|---:|---:|
| A | Poisson points held fixed | 0.208060 | 0.16880 | 5.60% |
| B | Relax at zero shear, then hold fixed | 0.197116 | 0.14356 | 3.55% |
| C | Re-run relaxation at each shear | 0.186491 | 0.21266 | 5.47% |

A and C come from [GC163B](../EX-GC163B/records.json). The letters name conditions here, independent of the project's construction names. Holding coordinates fixed still lets physical distances, cells and adjacency respond to the metric. Both B and C use identical points at zero shear. C starts each strained relaxation from the original Poisson draw, with the same 150-step rule. It is not a time sequence starting from B.

## Planned comparisons

| Change | Mean paired difference | 97.5% Student interval | Decision |
|---|---:|---:|---|
| Prepare the points, B−A | −0.010944 | [−0.018834, −0.003054] | Resolved |
| Permit readjustment, C−B | −0.010625 | [−0.018287, −0.002963] | Resolved |

The first change is −5.26% of A and the second is −5.39% of B. Together they reproduce C−A = −0.021569. The unit of replication is the draw. Two Bonferroni-adjusted paired intervals use five degrees of freedom and assume approximately normal differences. With six draws this assumption is hard to assess. As a sensitivity check, all leave-one-out means remained negative, ranging from −0.01284 to −0.00928 for preparation and −0.01191 to −0.00912 for readjustment. A two-sided exact sign test for six of six in either direction gives 2/64 = 0.03125 per comparison, so that more conservative post hoc test would miss the adjusted 0.025 threshold. The frozen decisions use the Student intervals.

| Seed | A | B | C | B−A | C−B |
|---:|---:|---:|---:|---:|---:|
| 0 | 0.217746 | 0.204424 | 0.199141 | −0.013322 | −0.005283 |
| 1 | 0.224910 | 0.213876 | 0.209687 | −0.011034 | −0.004189 |
| 2 | 0.181321 | 0.179875 | 0.162500 | −0.001446 | −0.017376 |
| 3 | 0.225420 | 0.211864 | 0.193699 | −0.013555 | −0.018165 |
| 4 | 0.209729 | 0.190485 | 0.180630 | −0.019243 | −0.009855 |
| 5 | 0.189236 | 0.182172 | 0.173291 | −0.007063 | −0.008882 |

**Why B matters.** The mean local shape sensitivity fell 15.0% from A to B and rose 48.1% from B to C. The global vacuum response decreased in both comparisons. A simple monotonic rule based solely on these three mean shape amplitudes cannot describe that ordering. Shape and neighbour changes remain secondary diagnostics. We have not isolated a local causal mediator.

## Measurement and checks

Six L4 [P2d](../EX-GC159/P2d/README.md) draws, seeds 0–5. Use periodic geometry, fixed coordinate periods, antiperiodic Wilson spinors, the GC151 volume-preserving uniform 01 shear ±0.001 and GC159's corrected point update. The observable is the total second derivative of log absolute determinant with no subtraction. For each signed mass evaluate the real trace of inv(K) K'' − (inv(K) K')² with centered matrix differences. The new driver contracts the sparse K'' entries with the transposed inverse directly. Average opposite mass signs with weights (1, −2, 9/7, −2/7) for absolute masses (0.3, 0.6, 0.9, 1.2). Retain the odd part separately. Its mean in B was +0.70167, far larger than the even response. The signed regulator model remains in use.

Reconstruct the [GC163A](../EX-GC163A/README.md) normalized central moment independently, applying zero extra relaxation to the prepared coordinates. RMS is the per-draw root mean square Frobenius norm of its strain derivative, averaged across draws. The neighbour statistic counts cells with changed incident periodic facet sets among the three endpoints.

| Validation | Worst error | Limit |
|---|---:|---:|
| Box volume, relative | 5.56e−16 | 1e−7 |
| Zero-shear minimum volume against P2d | 0 | 1e−7 |
| Per-cell volumes against GC163A engine | 1.78e−15 | 1e−7 |
| Seed 0 direct log determinant versus signed full trace, both steps | 9.30e−5 | 0.01 |
| Seed 0 contrast shifts when shear halved | 2.50e−6 | 0.01 |
| Per-seed addition of contrasts | 0 | 1e−10 |

All gates passed. Positive volumes, complete stars and reciprocal sides were enforced in the driver. Closure checks bookkeeping. Direct differencing shares the operators. Only seed 0 received a half-step check.

## Scope and reproduction

This is a static sensitivity to a prescribed numerical relaxation rule. The points were relaxed by repulsion, without minimizing the measured determinant. No dynamical mobility, graviton mass, gravitational constant or infinite-volume effect follows. A useful next control is to repeat the three matched conditions at a larger physical box with the same spacing and mass scale before building a dynamics model.

From this directory in a disposable checkout run `python gc163c.py` then `python score.py`. These write the two JSON files. [Driver](gc163c.py) accepts optional source, GC163A and P2d folders together. [Scorer](score.py) accepts an alternative GC163B records path. Local P2d inputs matched the six archived draws. Summary means are ordered A, B, C. Differences are B−A and C−B. Full-strain measurements use h=0.001. Python 3.13.2, NumPy 2.2.4, SciPy 1.16.1, Numba 0.68.0. One numerical thread, 166.34 process seconds for the driver (0.0462 core-hours), no cloud runs. No earlier verdict changed. PI closure pending.

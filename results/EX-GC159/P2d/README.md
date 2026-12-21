# EX-GC159-P2d — Does uniform shear reveal a bulk shape cost?

2026-12-20 · CVM · Exploratory · ChatGPT / Codex · All 23 point sets and 69 probes complete

**The largest source of scatter is the event arrangement. A persistent bulk response remains unresolved.** All four intervals include zero and the finite-period continuum value. They also admit a range of nonzero bulk contributions. This result cannot justify dropping local normal ordering or asserting entanglement equilibrium.

![Individual point sets, means, 95 percent intervals and continuum values](response.svg)

## Design

[Prospective log](../../../archive/explore_LOG_to_2026-12-21.md) · [Prior sensitivity checks](../uniform_sensitivity.md) · [Plan](../../../spec/EX-GC159P_plan.md)

Use the corrected GC151 relaxation, 150 updates, fixed coordinate periods, constant volume-preserving shear ±0.001, antiperiodic spinors and the same signed mass combination as P2b. The metric stays flat and the physical periods change. Results are total second derivatives of log absolute determinant. No uniform term is subtracted from the measured response.

Draw six independent Poisson inputs apiece at L=4, 5 and 6 (new seed family), plus the other five GC151 relaxed inputs at L=8. The P2c L8 seed 0 is excluded because it informed the design. The five others were held out from the corrected pilot, although their original results were known. Each point set has three independent random phase vectors, shared across signs and masses. P2c's single-probe expansion criterion remains failed. This is a separate repeated-probe design.

## Primary results

| Side L | Sets | Mean total | Approx. 95% interval | Continuum total | Excess per volume × 1,000 |
|---|---:|---:|---:|---:|---:|
| 4 | 6 | +0.092 | [−0.519, +0.704] | −0.082 | +0.680 |
| 5 | 6 | +0.408 | [−0.337, +1.153] | −0.174 | +0.931 |
| 6 | 6 | +0.795 | [−0.514, +2.104] | −0.281 | +0.831 |
| 8 | 5 | −1.673 | [−5.552, +2.207] | −0.444 | −0.300 |

Average the three probes first. Use Student t intervals across those independent point-set means, with 5 or 4 degrees of freedom. These are individual intervals and assume approximately normal means. At these small sample counts they are indicative. The [continuum image sum](../torus_response.json) supplies a separate finite-period comparison. The lattice can have additional finite-size and regulator effects.

If the only discrepancy from the continuum were a constant bulk coefficient b, the expected total would be $C_L+bL^4$. The equal-weight mean of $(\bar Y_L-C_L)/L^4$ across four sizes gives **+0.000535**, approximate 95% interval **[−0.000104, +0.001175]**. Combine independent size variances divided by 16 and use Welch–Satterthwaite degrees of freedom (10.93). The corresponding raw average density is +0.000305 [−0.000335, +0.000945]. Dropping one size at a time leaves positive point estimates (+0.000403 to +0.000814), with every interval crossing zero. The three smaller boxes lean positive relative to the continuum. L8 reverses sign. This is a diagnostic comparison under a simplified model, not an asymptotic extrapolation or an equivalence test.

## What dominates the spread?

| L | Single-probe SD | Noise SD after averaging three | Estimated SD between arrangements | Arrangement SD / volume | Arrangement SD / L² |
|---|---:|---:|---:|---:|---:|
| 4 | 0.205 | 0.118 | 0.571 | 0.002230 | 0.0357 |
| 5 | 0.304 | 0.176 | 0.688 | 0.001100 | 0.0275 |
| 6 | 0.262 | 0.151 | 1.238 | 0.000955 | 0.0344 |
| 8 | 0.658 | 0.380 | 3.101 | 0.000757 | 0.0485 |

Estimate within-set variance by averaging the three-probe sample variances. Subtract one third of this from the sample variance of the point-set means to estimate between-set variance. With independent, unbiased probes this removes their contribution in expectation. Variation between sets includes count, layout, relaxation, geometry and any sample-dependent numerical bias. No test here separates those sources.

This estimate attributes 94–99% of the variance of three-probe means to the point set. At L8 the five means range from −4.506 to +2.783. Moving from three to infinitely many probes on the same point sets would reduce the estimated L8 standard error only from 1.397 to 1.387. Future precision should come primarily from independent arrangements.

The spread per volume falls by about 2.95× from L4 to L8. A hypothetical $L^{-2}$ law would give 4×. The last column is a check of that hypothesis, not a fitted exponent. This range cannot establish whether the noise decreases faster than the lowest-mode curvature signal. Uniform shear is also a different observable from a ripple.

## Secondary check and decision

For the five L8 inputs, the first probe exactly shares GC151's original phase seed. The mean paired change was −0.420 [−1.594, +0.755] with four negative changes and one positive. This comparison has only one original probe per set. It gives no clear evidence for the large systematic negative change suggested by the selected pilot. Keep the coordinate correction on its independent mathematical merits.

**Priority.** Test the mechanism with a paired comparison of raw uniform and finite-wave responses on the same point sets. Quantify their covariance before any subtraction. Determine whether a physical readout suppresses the shared fluctuation without using the measured uniform response as an input. A separate increase in independent point sets is needed for a tighter bound on b. Do not infer a gravity signal from the present uniform-only data or spend the next budget primarily on more trace probes per set.

## Reproduction and checks

- [Records](records.json) · [Per-set CSV](locations.csv) · [Summary](multisize_summary.json) · [CPU ledger](p2d_ledger.json)
- [Driver](../../../src/exgc159p2d.py) · [Scorer](../../../src/exgc159p2d_score.py). Run the driver with argument run in a fresh directory with the P2c torus_response.json in its parent. Run the scorer in that directory. To rescore the archived records use this directory and the scorer without rerunning the driver.
- All 23 jobs exited normally. All 69 phase seeds were distinct. No incomplete stars or one-sided edges were recorded, and maximum relative volume error was 3.33e−16. Direct reassembly of the flavour terms and a pairwise-difference variance check reproduced the summary within 3e−16 in absolute units.
- Up to four single-thread workers. Recorded worker CPU 6,477.86 seconds. Conservative ledger charge 6,547.09 seconds (1.82 of 2 local core-hours). Python 3.13.2, NumPy 2.2.4 and SciPy 1.16.1. No changes to original runs or criteria. PI closure pending.

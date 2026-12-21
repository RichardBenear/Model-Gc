# EX-GC159-P4 — Does uniform shear change a local response?

2026-12-20 · CVM · Exploratory · ChatGPT / Codex · [P3 motivation](../P3/README.md) · [Exploration log](../../../archive/explore_LOG_to_2026-12-21.md)

**Yes for the tested finite realizations.** The mixed response depends on where the local deformation sits. Two translated profiles gave different responses on each of nine point sets, well above the observed numerical drift in the two tested examples. This defeats exact sample-by-sample cancellation in this finite implementation. It leaves open a statistical or large-volume symmetry. The interaction between separated bands was smaller and its mean sign was unresolved.

![Signed mixed responses, one row per point set](bands.svg)

## Test

Reuse the [P2d](../P2d/README.md) Poisson inputs for sides 4 (seeds 0–5) and 5 (0–2). Use 150 corrected relaxation sweeps at each metric, antiperiodic spinors and GC151 masses (0.3, 0.6, 0.9, 1.2) with weights (1, −2, 9/7, −2/7). Evaluate dense log absolute determinants directly. No stochastic trace probes or uniform subtraction enter the responses.

The solver supports metrics varying along one axis. The localized disturbances are planar bands, extended across the other three directions. Put $s=\sin(2\pi z/L)$, $f=\max(s,0)^6$, $g=\max(-s,0)^6$ and $u=1$. The peaks are half a period apart. The bands never overlap at nonzero amplitude but their closures touch. There is no empty buffer between supports. Put $h=a u+b f+c g$ into the transverse metric block with diagonal $\sqrt{1+h^2}$ and off-diagonal h. Its determinant is exactly one. The fixed coordinate periods mean that a uniform shear changes the physical torus. This is not a coordinate relabelling.

For signed log determinant W and two profiles p and q, evaluate

$$
H_{pq}=\frac{W(+,+)-W(+,-)-W(-,+)+W(-,-)}{4\epsilon^2}.
$$

Signs denote amplitudes $\pm\epsilon$ with $\epsilon=0.001$ and the third profile absent. Self-responses use the usual centered second difference. Each set requires 19 metric configurations and four masses. $H_{uf}$ is the change in the first band's generalized force per unit uniform strain, not the change of its stiffness (a third derivative). $H_{fg}$ measures coupling of the separated bands.

**Why translate the band?** In a translation-invariant linear response the uniform input only couples to the spatial mean. Both profiles average 5/32, so $H_{uf}=H_{ug}=(5/32)H_{uu}$, even when a homogeneous finite-period effect survives. The difference $D=H_{uf}-H_{ug}$ tests position dependence. A zero D alone would still allow a nonzero common response. Disorder and boundary effects that depend on the sample can both affect D.

## Primary measurements

Means ± standard errors across independent point sets. RMS measures typical size without sign cancellation. [Per-set data](mixed.csv) · [Summary and intervals](mixed_summary.json) · [All determinants](records.json)

| Quantity | L4, six sets | L5, three sets |
|---|---:|---:|
| Uniform self response | +0.139 ± 0.245 | +0.047 ± 0.341 |
| First local self response | −0.027 ± 0.063 | +0.098 ± 0.279 |
| Second local self response | +0.054 ± 0.035 | +0.162 ± 0.087 |
| Uniform × first | −0.029 ± 0.072 | +0.185 ± 0.415 |
| Uniform × second | +0.071 ± 0.036 | +0.111 ± 0.118 |
| D | −0.100 ± 0.093 | +0.075 ± 0.517 |
| RMS of D | 0.231 | 0.735 |
| Average mixed response less 5/32 of uniform self | −0.0006 ± 0.0405 | +0.141 ± 0.215 |
| First × second | +0.00547 ± 0.00419 | +0.00884 ± 0.00282 |
| RMS of first × second | 0.01085 | 0.00969 |

Example L4 seed 0 gives $H_{uf}=-0.1541$ and $H_{ug}=+0.1120$. Moving the same band across the box reverses the sign. The small L4 average common residual masks appreciable variation. Translation symmetry of the sampling law can produce a zero expected D without implying invariance in a single sample. Both approximate 95% Student t intervals for D include zero. For $H_{fg}$ they are [−0.0053, +0.0162] and [−0.0033, +0.0210]. Direct estimates show a mixed response in individual samples. They cannot establish a universal sign or a range law. Short links across the band boundary and relaxation of the points could contribute.

## Reliability and limitations

- L4 seed 0 D was −0.266090, −0.265371 at half strain and −0.266090 at doubled integration resolution. Its band coupling was 0.003376, 0.003369 and 0.003382. L5 seed 1 had the largest absolute D and was selected after inspection for a [half-strain repeat](L5_s8.json), giving 1.100246 versus 1.102860. Only the nine original sets enter the averages. The GC139 comparison on short pairs at 32 steps was within 7.8e−11. Production used eight steps for relaxation and 16 for geometry.
- No incomplete stars were accepted. Curved geometry gave up to three one-sided edges per build. The [L4 seed 0 control](checks.json) rebuilt every star. D agreed to displayed precision and the band coupling changed by less than 2e−7. Removing one-sided edges from this full rebuild changed D and band coupling by less than 3e−7 each. This check covers one set.
- Although the input metric preserves volume, the reconstructed cell-volume sum drifted by up to 1.60 parts per million. That is comparable to the squared strain. The [sensitivity run](volume/mixed.csv) scaled only mass-cell volumes to restore their sum, keeping the mesh, positions and link weights fixed. All 171 pre-rescaling volume sums reproduced the primary values. D kept its sign on eight of nine sets. Its RMS became 0.204 and 0.756. The smaller band coupling on L4 seed 0 changed from 0.00338 to 0.00633. Its mean became 0.00629 and 0.00888 on sides 4 and 5 respectively. This rescaling is a diagnostic change of the operator, not a derived correction. [Control summary](volume/mixed_summary.json) · [Control records](volume/records.json)
- Changing L here also changes band width. Two small sizes, few sets, and a fixed half-period separation do not give an infinite-volume test. The measured Hessian is one shear channel of a Euclidean vacuum functional. It does not measure a physical ball entropy, enforce stationarity or test all metric directions.

## Decision

Do not interpret the earlier uniform–ripple correlation as an exact microscopic shift symmetry. The strongest current finding is a reproducible local sensitivity on finite disordered point sets. For the next discrimination, hold band width fixed in spacing units while varying period, translate the band through several locations on each realization, and separate the spatial mean from the within-realization spread. Use bands with a nonzero gap for the interaction check. Audit the mass-cell volume prescription before interpreting a small mixed term as a nonlocal physical interaction.

## Reproduction and resources

From a fresh output directory run [driver](../../../src/exgc159p4.py) with argument run, then [scorer](../../../src/exgc159p4_score.py) and [mesh control](../../../src/exgc159p4_check.py) without arguments. Run the driver with arguments 5 8 separately for the targeted L5 repeat. In another fresh directory run the [volume sensitivity driver](../../../src/exgc159p4_volume.py) with argument run and then the scorer. Use the same Python environment as P2d plus Numba. The scorer can also use the archived records.json directly.

[Primary ledger](p4_ledger.json) and [volume ledger](volume/p4_ledger.json) charge 1,714 and 1,507 CPU seconds. With the half-strain L5 repeat, mesh checks and retries, about 1.12 local core-hours of 2 were used. An initial missing import stopped the launcher before determinant work. A missing validation field prevented the first mesh check from saving, requiring one repeat. Both were fixed. No prior scores or production code were changed. PI closure pending.

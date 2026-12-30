# EX-GC239 — Can the vacuum select local connections?

2026-12-30 · ChatGPT/Codex · EXPLORATORY · [Original plan 96e1892](../../spec/EX-GC239_plan.md) · [Primary results](scores.json) · [Additional controls](controls.json)

**Two rules selected short replacements without seeing coordinates. Neither maintained the original spatial locality through repeated exchanges.** The stronger rule, minimizing the final harmonic free energy, typically selected a pair in the shortest 2.5% of available replacements. After 2,048 exchanges the network nevertheless contained dense groups with weaker connections between them. The alternative, minimizing the sudden disturbance of the field, allowed shortcuts to accumulate. Neither rule met the joint preservation target on any of eight networks.

## What physical question was tested?

In [GC238](../EX-GC238/EX-GC238_note.md), disturbing adjacent sites a and b in opposite directions gave the same instantaneous energy release for thousands of choices of u,v when replacing a–b and u–v by a–u and b–v. Is there a physical distinction between them if the rest of the vacuum fluctuates?

We added a classical equilibrium small-phase field on the current graph. It is the quadratic gradient sector near alignment, with the constant phase removed. It is a simplifying model of a fluctuating background. We neither simulated a quantum vacuum nor evolved the full nonlinear GC238 field. Compare two different physical limits.

1. **Minimum disturbance.** If links change faster than the field can adjust, choose the exchange that minimizes the mean squared change of field energy at fixed instantaneous field. This is a proposed selection principle. Energy conservation alone does not require this ranking.
2. **Minimum free energy.** If the field equilibrates, favor the final graph with the lowest classical harmonic free energy at fixed temperature. This is a greedy comparison among available moves, not a thermal sampling law.

Both use graph information alone. A random legal choice measures the effect of degree conservation by itself. The choice to propose an exchange, the initial contacts, the allowed two-edge moves and the preference for the best candidate are supplied. No physical timescale or reconnection rate is inferred. The rules consult the entire network through its correlations, so short selected links do not establish causal locality of the update itself.

[GC32C](../results/EX-GC32C/EX-GC32C_note.md) minimized quantum zero-point energy and found clustering. [GC33A](../results/EX-GC33A/EX-GC33A_note.md) and [GC186](../results/EX-GC186/EX-GC186_note.md) explain why fixed counts alone are insufficient. [GC159](../results/EX-GC159/relational_hopping_analysis.md) and its [fixed-volume test](../results/EX-GC159/fixed_volume_entanglement_analysis.md) distinguish matter–graph correlations from entropy stationarity. Here the new observable is the hidden spatial length of competing GC238 exchanges and its drift under repeated selection. The plan records the catalog and archive search.

## Measurements

We reused the eight 256-site four-dimensional geometric networks from GC238. The first proposal used the exact GC238 source edge. All eight candidate counts matched GC238. Subsequent proposals selected a random current edge for a hypothetical fresh two-site pulse against an otherwise uniform configuration. We ranked all legal partners for that edge. The primary runs executed one exchange per proposal, preserving degree at every site. The coordinates were used for the initial source selection and scoring only. Graphs stayed connected. No candidate had to be rejected for disconnection.

A replacement's percentile compares the sum of its two new lengths with the sums of all legal replacements at that step. Low is short. The initial median percentiles across the eight specific GC238 pulses were 1.89 for minimum disturbance, 13.25 for free energy and 44.75 for random. The table uses median within-run percentiles over all proposals, then medians across graphs. All other entries are graph medians at the indicated endpoint.

| Rule | Replacement percentile | RMS link length | Long links | Hop rank | Spectral gap | Clustering | Original links retained |
|---|---:|---:|---:|---:|---:|---:|---:|
| Initial | — | 1.467 | 5.0% | .855 | .182 | .420 | 100% |
| Minimum disturbance | 5.91 | 2.045 | 38.2% | .482 | .327 | .154 | 49.1% |
| Minimum free energy | 2.54 | 1.855 | 28.6% | .636 | .063 | .550 | 51.6% |
| Random | 49.41 | 2.784 | 65.0% | .228 | .608 | .106 | 28.9% |

Long links exceed the original network's 95th length percentile. Hop rank measures how well fewest-link distances order hidden Euclidean distances (Spearman). Clustering is the fraction of connected triples closed into triangles. A smaller normalized Laplacian gap indicates slower mixing and possible bottlenecks. The free-energy graphs remained connected. Their reduced gap, increased clustering and longer mean path (2.58 to 2.99) are evidence of grouping. Minimum disturbance reduced the mean path to 2.16 as links stretched across the original layout.

| Exchanges | Initial | 128 | 512 | 1,024 | 2,048 |
|---|---:|---:|---:|---:|---:|
| Hop rank, minimum disturbance | .855 | .791 | .704 | .620 | .482 |
| Hop rank, free energy | .855 | .844 | .803 | .730 | .636 |
| Hop rank, random | .855 | .662 | .473 | .308 | .228 |

The plan required a median percentile below 25, RMS link length within 15% of its starting value, retention of at least 80% of the initial hop rank and a gap between half and twice its starting value, jointly on six of eight networks. **0/8 for each rule.** Short relative to a menu of mostly long alternatives can still mean longer than the links removed. After an exchange, subsequent choices refer to the changed graph. Repeated four-site sets were uncommon (median counts beyond first use 9.5, 16 and 0 respectively). The 2,048 exchanges replaced 4,096 edge slots with repeats allowed.

## Preservation versus formation

After five accepted degree-preserving random swaps per edge, the minimum-disturbance rule had very little locality to inherit. Mean hops scarcely changed (2.060 to 2.064), clustering dropped from .101 to .068, and the normalized gap fell from .615 to .485, still far above the geometric starting value .182. The original coordinate rank fell from .145 to .065. Recovery of the discarded original labels is not expected. The intrinsic statistics also gave no clear sign of rebuilding an extended network like the starting one. These small graphs cannot decide whether some other emergent geometry exists. The free-energy rule was tested for preservation on intact starts only.

## Additional controls after seeing the results

Logged at 58b7b30, with no change to the original scores.

- Allow staying if no free-energy decrease is available. This compares the vacuum alone, omitting a pulse bonus. Median accepted exchanges fell to 1,475 of 2,048. Final hop rank .651, gap .063 and long links 27.9%. Allowing refusal did little to prevent clustering.
- Keep the initial covariance for minimum disturbance, a deliberately supplied memory of the initial layout. Final rank .550, gap .302 and long links 33.2%. Memory improved retention but still missed the joint target on all eight graphs.

## Calculation and audit

Write L for the unweighted Laplacian and G for its inverse on mean-zero fields. The thermal covariance is proportional to G. Common temperature, coupling and mean-degree factors cancel in the rankings. For unit site vectors define x = e_a − e_v and y = e_b − e_u. The exact change is ΔL = xyᵀ + yxᵀ. Define A = xᵀGx, B = yᵀGy and C = xᵀGy. A and B are effective resistances of the crossed pairs.

- For energy φᵀLφ/2 the sudden change is (xᵀφ)(yᵀφ). Gaussian fourth moments give the mean square up to a common factor as AB + 2C². This includes the squared mean.
- The determinant ratio on the mean-zero space is (1+C)² − AB by a rank-two determinant update. Free-energy change is proportional to its logarithm. By the matrix-tree identity this is also the ratio of spanning tree counts before taking the logarithm (new divided by old). Favoring fewer spanning trees can favor bottlenecks.
- The implementation adds the constant-mode projector before inversion. It cancels in differences. Rank-two inverse updates were checked against direct inversion every 128 primary moves, maximum absolute error below 6e-16. The replay checked every proposed edge transition and all stored graph snapshots. At five steps on each path it evaluated full determinant ratios and Gaussian trace moments directly. Maximum absolute discrepancy was 1.33e-12.

From the repository root with NumPy and SciPy run [python src/exgc239.py](../../src/exgc239.py), then the same command with **--controls**, then [python src/exgc239_summary.py](../../src/exgc239_summary.py) and [python src/exgc239_check.py](../../src/exgc239_check.py). The two sweeps used about 38 CPU seconds combined. Each compressed moves array records a,b,u,v, percentile (−1 for refusal), summed replacement length, determinant ratio and current-field disturbance. Memory uses the initial covariance to select but records current disturbance. File prefixes quiet, free, random, mixed, stay and memory correspond to the two primary rules, random, scrambled quiet, optional free-energy moves and fixed-memory quiet. Seeds 0–7 are the independent units.

**Decision.** The vacuum correlations break the tie in GC238 and offer a measurable bias toward short links. Neither bias provides a sufficient principle for maintaining locality. A useful physical explanation must distinguish a network that retains extended structure from both a shortcut-rich network and a collection of nearly isolated groups. These results give no basis for claiming a fundamental law or gravitational source.

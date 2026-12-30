# EX-GC237 — Does a disturbed correlation map predict probe timing?

2026-12-30 · ChatGPT/Codex · EXPLORATORY · [Plan, 9ea43fa](../../spec/EX-GC237_plan.md) · [Primary records](scores.json) · [Sensitivity](sensitivity.json)

**A local energy pulse changed both the map and an independent probe's response. The map changes did not predict the timing changes on any of eight networks by the planned criterion.** An undisturbed GC236 map ranked response times reasonably well (median Spearman 0.707 on the first preparation). The median association of changes was 0.022, compared with 0.025 using the wrong source location. Recovering the general layout and measuring a deformation are different tasks.

## What changed physically

Eight 256-site GC217 clipped four-dimensional networks (seeds 0–7) retained their contacts, detunings and coupling g=8 throughout. We rotated one site's phase by one radian, keeping its magnitude fixed. This injects energy on incident links without changing total norm. The pulse then evolved freely. We tested two locations per graph, the closest sites to the center and the quarter-box point. The pulse energy depends on degree, so moving it is a location control with some variation in strength.

For the aligned background the added energy is twice (1 minus cos 1) times the site's degree divided by mean degree. Median initial energy over 16 pulses was 1.376 model units. Splitting each edge energy equally between endpoints and subtracting the source-free evolution, the source and its neighbors accounted for 99.35% of net excess energy at t=.35 and 92.21% at 1.5. This is a signed local energy difference, not a probability distribution.

We launched small opposite phase probes at each of 12 other sites on separate copies, without the mapping jitter. Central differencing at amplitude 0.0001 isolates the response to the probe in each background. For each of 3,036 directed pairs per graph we integrated the squared complex response through t=1.5 and interpolated the time at which half the integral had accumulated. We excluded the emitter itself and both source sites from receivers. The primary probes start simultaneously with the source. The separate delayed check below tests temporal ordering.

| Probe measurement | Median over graphs |
|---|---:|
| Undisturbed midpoint time | 1.2973 |
| RMS shift, all pairs | .00763 |
| RMS shift, either endpoint adjacent to the source | .01310 |
| RMS shift, neither endpoint adjacent | .00160 |
| RMS change of integrated response relative to baseline RMS | 1.17% |

The near shift exceeded the remote shift on every graph. Both advances and delays contribute to RMS. This timing measure depends on pulse shape, scattering and the integration window. The baseline midpoint lies near the window end. It does not measure a wavefront speed or establish a gravitational time delay.

## The reconstructed map

Each map uses 2,048 independent initial phase jitters uniform on ±.05, paired across source off, A and B. At t=.35 we measured signed Pearson correlations and joined sites if either ranked the other among its ten most correlated partners. As in [GC236](../EX-GC236/EX-GC236_note.md), the map uses normalized graph eigenvectors converted to random-walk coordinates. We fixed four axes to isolate length changes and divided each map by its RMS pair distance. The decoder receives no positions, edges or probe measurements. Removing scale means that uniform expansion is unobservable here. A second preparation used entirely fresh jitter.

The baseline rankings of probe times using true distances, shortest contact counts and the two maps were .843, .866, .707 and .714 respectively. Correlation with the original spatial distances stayed near .81 with and without the source. The paired source changed about 2.14% of inferred edges (symmetric difference divided by union). The typical RMS length change was .0218 compared with .0869 between two independent undisturbed maps. Matching the jitter isolates an intervention within a preparation, but repeatability of the inferred change was low.

## Decision

For every graph, correlate the change in distance with the change in midpoint time, predicting that longer paths take longer. Average the two source correlations within a graph. Advantage subtracts the corresponding score using the other source's deformation. Repeat is the rank correlation between changes reconstructed from independent jitter ensembles. A graph needed correlation at least .30 and advantage at least .15 on both preparations plus repeat at least .50. The planned target was six graphs.

| Seed | Correlation 1 | Correlation 2 | Advantage 1 | Advantage 2 | Repeat |
|---:|---:|---:|---:|---:|---:|
|0|.087|.052|.034|−.006|.207|
|1|−.249|.006|−.172|.099|.199|
|2|−.031|−.002|.036|−.0004|.054|
|3|.100|−.058|.057|−.031|.003|
|4|−.007|.044|−.033|−.008|.163|
|5|.032|.087|.013|.082|−.043|
|6|−.025|.072|−.089|−.005|.136|
|7|.035|.030|−.032|−.051|.194|

**0/8 met the criterion.** At the earlier 20% crossing, the median change association was .027. Near and remote midpoint associations were .031 and −.011. Summary values use medians over graphs after averaging over both sources and, when applicable, both map preparations unless otherwise indicated. Pairs sharing emitters or a graph are not independent replicates.

## Sensitivity after the primary result

Because changes were smaller than independent map noise, we logged an additional check at cb2684e. We differentiated every split evolution step through .35 with respect to every initial phase. For independent equal-variance infinitesimal jitter, correlations are dot products between normalized rows of this phase Jacobian. This removes Monte Carlo noise while changing the jitter regime. We compared the same neighbor decoder with continuous Euclidean distances between those normalized rows, bypassing the ten-neighbor threshold. The latter measures similarity of responses in a high-dimensional space. It is not a four-dimensional location estimate.

We also launched probes after the source evolved for .35, rotating each emitter relative to the actual evolving background, then measuring for another 1.5 time units. The map precedes those probes.

| Map | Probe launch | Baseline timing rank | Change rank |
|---|---:|---:|---:|
| Neighbor map | 0 | .704 | −.009 |
| Continuous response distance | 0 | .905 | .055 |
| Neighbor map | .35 | .705 | .040 |
| Continuous response distance | .35 | .905 | .038 |

The continuous measure tracks ordinary response timing particularly well. Both measurements depend on the same evolution operator, so this agreement alone is weak evidence for a physical metric. Changes remained poorly predicted even with delayed launch and without the neighbor threshold.

## Scope and verification

The result limits the use of these reconstructed distances as a local ruler for this transient excitation. Direct nonlinear interaction with the evolving background can alter a probe on fixed wiring. The study does not identify a causal pathway through geometry. It does not address self-adjusting links, stationary bodies, other fields, or quantum mutual information. GC226 concerned a static source and its conclusion is unchanged.

- Run [python src/exgc237.py](../../src/exgc237.py), then [python src/exgc237_check.py](../../src/exgc237_check.py) and [python src/exgc237_late.py](../../src/exgc237_late.py) from the root with NumPy and SciPy. The primary and sensitivity simulations took about 41 CPU seconds combined.
- Each seed archive stores directed endpoints, inferred edge sets, normalized distances for the probe pairs, the two crossing times and integrated response, local energies, source contacts and hop distances. Conditions are off, A, B. Local energy times are 0, .35, 1.5. The checker recomputes correlations and verdicts from the arrays by ranking then taking Pearson coefficients.
- The symmetric step .025 conserved total probe norm within 1.0e-10 and total energy within .00754 absolute. Maximum mapping drift per site was 9.5e-14 and 1.79e-5 respectively. On seed 0 halving the step changed timing shifts by 1.30% relative RMS (rank .99993). Halving probe amplitude changed them by less than one part per million relative RMS. In the delayed diagnostic the seed-zero continuous change rank was .00282, .00273 with half step and .00282 with half probe.

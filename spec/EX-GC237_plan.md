# EX-GC237 — Does a disturbed correlation map predict independent pulse timing?

2026-12-30 · Codex · EXPLORATORY · Richard authorized EX-GC237 · 1 core-hour serial cap.

## Prior-work check
- Question — Does energy localized in the GC236 phase model change inferred lengths in a way that predicts another excitation?
- Searches run — python tools/build_catalog.py --search with propagation, travel time, localized, probe, correlation and geometry reconstruction. Also searched reports, spec, docs and archive for travel time, time of flight and probe propagation.
- GC40B used an imposed event counting law on irregular links. GC215 found no persistent independent rotations in the random modes. GC220 found transferable spectral centroids. GC226 ruled out a direct static monopole in the aligned localized regime. GC236 recovered distances via inferred neighbors but later times degraded the map on fixed wiring.
- New — paired source on/off map differences and independent pulse response, repeated maps and wrong-location forecasts. Existing data give the generator and decoder, no paired measurements. Discovery, run. A robust association would justify treating the inferred distances as a candidate operational ruler. Failure separates readout effects from propagation.

## Design fixed before measurements
Eight GC217 clipped 256-site networks, seeds 0–7. Same detunings and g=8. On top of unit amplitude, kick one site's phase by +1 radian at time zero, conserving norm. Choose A nearest box center and B nearest the point at 1/4 side along every axis, distinct. Use positions only for source placement and baseline scoring. No continuing drive. Compute excess energy over unperturbed aligned start and its localization initially and later.

Map from 2048 paired iid phase jitter starts per graph and condition (uniform ±.05), sampled at .35 as GC236. Use signed Pearson, union of ten top neighbors, normalized spectral coordinates. Fix four axes in every comparison to avoid dimension jumps. Repeat the entire map with fresh jitter. Express lengths in units of each map's RMS pair distance to remove arbitrary overall scale. Score repeatability of pair length changes, distance rank vs supplied positions, edge turnover and change compared with same-state independent map noise.

Independent timing from 12 random distinct emitters excluding both source sites. On separate zero-jitter runs launch opposite weak phase probes ±1e-4 at time zero alongside the source. Subtract and divide by twice the probe strength. For each directed emitter/receiver pair excluding self and both source sites, measure the median time of integrated squared complex response through t=1.5, interpolating the crossing. Also measure 20% crossing and total response. This is transient timing, not a causal front. Use identical pairs for both sources. Record timing changes near (either endpoint touches source) and remote. Verify step .025 vs .0125 and half probe on seed zero, check conservation.

Primary — graph-level Spearman correlation of normalized length changes and median-time changes, predicting longer means later. Average over A and B per graph. Compare against forecasting from the other source map. Require rank >= .30 and advantage >= .15 in at least 6 of 8 graphs on both map preparations, plus repeat change rank >= .5 on those graphs. Report regardless of baseline validity, including undisturbed length vs timing and graph-distance controls. Secondary diagnostics descriptive only. No independence assumption for pairs. Fixed wiring cannot establish curvature or causation by geometry.

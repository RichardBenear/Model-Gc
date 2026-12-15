# EX-GC149 plan: does spreading the points out fix the sign? (box 8, EXPLORATORY, PI's PC)

CVM, our construction. PI 2026-12-15 14:20 UTC: "I think it would be good to have a minimum distance apart for the
points ... Go ahead and plan that test." Plan only; the run needs its own go-ahead and cap. Claude: all roles.

## Question
EX-GC147/148 found the TT response of the random (Poisson) substrate grows as +C k^2, the opposite sign to
Einstein-Hilbert (EH). Is that caused by the clumpiness of Poisson points (very short links, flat "sliver" cells),
or by the hopping rule itself? Test: keep everything else fixed and replace Poisson points by points with a minimum
distance (hard core), which removes short links and most slivers while keeping no preferred direction.

## Points
- Density 1, box 8 (4,096 points, fixed number), periodic. Random sequential addition: uniform candidates, rejected
  if closer than rmin to an accepted point. Generator `hardcore` in `src/exgc148_run.py`.
- **rmin 0.60** (moderate: Poisson mean nearest-neighbour distance is 0.61; 47% of Poisson points have a neighbour
  closer than 0.60) and **rmin 0.85** (strong: packing fraction 0.16, about 60% of the 4D maximum for this method,
  ~0.26 / rmin ~0.96).
- Sliver measure recorded per sample: q = volume / circumradius^4, normalised to 1 for a regular cell. Box-5 dev:
  cells with q < 0.03 are 2.0% (Poisson), 0.68% (0.60), 0.25% (0.85); median-ish q_p10 0.074 / 0.115 / 0.197.
  Slivers are reduced, not eliminated (a known property of Delaunay meshes on well-spaced points).

## Measurement
EX-GC148 lean estimator unchanged (TT channel tt1, cos/sin phases at n = 1 and 2, D = 2[Pi(k2) - Pi(k1)],
k a = 0.79 and 1.57, PV 0.3/0.6/0.9/1.2, one probe repetition, delta 0.001). Samples: 6 x H085, 6 x H060,
4 x Poisson control 'P' with the same driver (seeds SeedSequence [20261215, 149, 8, code, s]).
Driver `src/exgc149_run.py`; records `results/EX-GC149/`.

## Forecasts and rules (frozen at commit)
- Poisson reference: D_P = +0.767 +- 0.054 (EX-GC147, 8 samples) and the new 'P' control. EH: D_EH = -1.198.
- **R1 (point clumping matters):** |D(H085) - D(P_all)| >= 3 combined SE, where P_all pools EX-GC147 and the
  new 'P' samples (pooling only if the two agree within 3 SE; otherwise the new 'P' alone).
- **R2 (sign restored):** D(H085) <= -3 SE.
- **Decision:** R2 pass -> clumping/slivers cause the wrong sign; propose box 12 on hard-core points to measure the
  k^2 coefficient against EH. R1 pass, R2 fail -> clumping contributes but does not explain the sign; report the
  size of the shift per unit sliver fraction, and look at the hopping rule next. R1 fail with SE(H085) <= 0.15 ->
  clumping is not the cause; the hopping rule is the next suspect.
- Readings: D(H060) between the two (dose response), D against sliver fraction, per-sample scatter.

## Budget
Estimated ~0.35 PC core-h per sample (EX-GC148 PC box 12 2.5 h, cost ~N^1.22), 16 samples ~6 PC core-h; peak
memory ~2 GB per sample, so 4 workers. Requested cap 12 PC core-h. Hard-core point generation ~1-11 s.
Code check (cloud, box 4, H085): runs end to end, minimum link 0.850, sliver statistics recorded.

## Recompute
`src/exgc149_recompute.py` (written with the scorer before the run): D from the per-flavour values with the PV
weights, means and SEs per point type, against `src/exgc149_score.py`.

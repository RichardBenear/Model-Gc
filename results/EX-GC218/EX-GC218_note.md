# EX-GC218 — Global coherence under a long-wavelength phase disturbance

2026-12-27 · Codex · EXPLORATORY · [Frozen plan](../../spec/EX-GC218_plan.md) · [Scores by graph](scores.json)

## What we changed

[GC216](../EX-GC216/EX-GC216_note.md) tested conservative retention and [GC217](../EX-GC217/EX-GC217_note.md) scaled up small random phase errors. The catalog also includes GC103 on link waves, GC158 on a long-wave coefficient and GC215 on phase directions. I found no prior comparison of smooth phase offsets and random jitter in this conservative model.

On each of the same four clipped 4D Voronoi networks per size we found the smoothest nonconstant pattern available. Mathematically this is the first nonzero eigenmode v of the mean-degree-normalized graph Laplacian L, with mean zero and RMS one. It minimizes squared phase differences across links at fixed variance. It need not look like a plane wave or point along a particular axis. We set z = exp(i a v) once at time zero, then freely evolved

    i dz/dt = Lz + [epsilon + g (|z|^2 - 1)] z

with the original static detuning and g = 8. There is no continued forcing. The g = 0 control retains neighbor coupling. Global R is the magnitude of the mean complex field. Phase-only order removes amplitude variation. Near and far are mean cosines of phase differences at distances 0.75–1.25 and at least one box side respectively. Each table entry summarizes four graphs by their median after time averaging over 100–200, except initial values and extrema. Low and high are medians of each graph's sampled late extrema.

## A. Same initial energy per site as GC217 (0.00082)

All 16 maintained high global order by the planned rule (late mean R at least .95 and sampled late minimum at least .90). The smooth pattern costs less energy per unit variance as the graph gap falls, so the same budget buys a wider phase spread. For small offsets the energy is approximately gap times a squared. The measured global penalty relative to jitter grew even while near agreement held steady.

|Sites|a radians|Initial R|Late R|GC217 jitter R|Near|Far|
|---:|---:|---:|---:|---:|---:|---:|
|32|.048|.9989|.9980|.9984|.9976|.9948|
|128|.062|.9981|.9973|.9980|.9971|.9924|
|512|.085|.9964|.9965|.9981|.9972|.9891|
|2048|.118|.9931|.9949|.9981|.9972|.9835|

## B. Same large phase spread (0.60 radians RMS)

All 16 retained order within the planned one-sided tolerance (late R at least initial R minus .05). Only 10 recovered to the high-order criterion above. No linear control met either criterion. Energy per site here declined from .1124 to .0210, still well above A. Differences between A and B cannot isolate wavelength.

|Sites|Initial R|Late R|Low|High|Near|Far|Linear late R|Recovered|
|---:|---:|---:|---:|---:|---:|---:|---:|---:|
|32|.865|.952|.922|.984|.943|.862|.773|2/4|
|128|.854|.965|.946|.978|.962|.896|.638|4/4|
|512|.837|.963|.923|.986|.978|.872|.540|3/4|
|2048|.834|.947|.893|.991|.988|.816|.344|1/4|

The largest networks could agree closely nearby while their distant regions drifted apart and realigned. On [one graph](n2048_s1.json) R reached .993 at t=50, fell to .862 at 110 and returned to .991 at 160. The ten-unit trace undersamples the oscillation. Use the half-unit statistics for extrema. Median late phase-only order at 2048 was .948, close to R, so amplitude weighting alone does not explain the deficit.

## Checks and interpretation

Run python src/exgc218.py then python src/exgc218_scores.py with GC217 files present. The [solver](../../src/exgc217.py) samples every .5. Raw trace_10 columns are R, phase-only order, edge, near and far. Maximum sampled norm and energy errors per site were 3.94e-13 and 9.70e-5 or less. Halving the .02 step on seed zero at each size shifted late mean R by at most .00334, within .01.

**Two duration flags.** Comparing 300–400 with 100–200 on seed zero, B rose from .9325 to .9492 at 512 and .9414 to .9627 at 2048. The latter minimum rose to .9357, changing its classification. Other shifts were below .005. These finite-window counts cannot establish permanent failure or a monotonic size trend. Extend all large B runs and track energy in the initial mode to distinguish reversible exchange from redistribution into other modes.

This tests a single prepared mode per graph in classical auxiliary time. It does not establish spontaneous order, response to continuous forcing or the dynamics of a physical vacuum.

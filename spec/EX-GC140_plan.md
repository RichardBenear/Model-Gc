# EX-GC140 plan: "one G" rerun on the exact-geodesic random spinor substrate, 2+1D (EXPLORATORY, PI PC)

CVM, our construction. PI 2026-12-11 (card): "Plan it for my PC (~25 core-h)". **Not run.** Needs a go-ahead and a
cap: requested **65 core-h on the PI PC** (in-run stop 60; estimate 45-63 PC core-h, ~6-8 h wall with 8 workers).
Forecasts below are frozen with this commit. Driver `src/exgc140_run.py` is committed with this plan.

## Question (same as EX-GC138, now with a construction that is exact under coordinate changes)
On random points with no labels, is the spinor vacuum's response to curved metrics the exact continuum one-loop
response plus ONE covariant local action (one Newton constant + curvature-squared terms, no graviton mass)? GC138
could not answer this because its cells were not intrinsic (longitudinal pure-gauge leftover 2.57). EX-GC139 rebuilt
the cells with exact geodesics (leftovers -2e-10 / -9e-8) and an 8-sample look at L12 put both channels near the
continuum (TT -0.019 +- 0.023 vs -0.0206; conformal +0.032 +- 0.019 vs +0.0812).

## Engine
- `src/exgc139.py` (exact Riemann normal coordinate stars, geodesic edge lengths and directions, Spin(3) lift of
  parallel transport along the edge geodesic), Wilson r = 1, antiperiodic, ln|det| by sparse LU.
  Robustness change made while writing this plan (no effect on any converged pair): non-finite coordinates of a
  diverging far-pair shot are mapped into the Christoffel table instead of raising, and are then dropped by the
  existing finiteness/residual checks.
- Metrics tt1 (det g = 1) and conf1 (volume preserving, same points by 1D remap), wave along x2, k = 2 pi n/L,
  eps = 0.5. Observable Delta = (F(+eps) + F(-eps))/2 - F(0), same points at every eps.
- PV set m 0.3, 0.6, 0.9, 1.2 with c 1, -2, 9/7, -2/7 (STr M^0 = M^2 = M^4 = 0), unchanged from GC138.
- Continuum target T: `src/exgc137c.py`, cutoffs 9 and 13 (cutoff 13 used). Geometry: `src/exgc137geo.py`.

## Production (seeds 140000000 + 1000 L + 10 n + s; interleaved so a stop leaves balanced points)
| point | k | samples | channels |
|---|---|---|---|
| L12, n 0 (uniform shear) | 0 | 40 | tt1 |
| L12, n 1 | 0.524 | 80 | tt1, conf1 |
| L16, n 1 | 0.393 | 60 | tt1, conf1 |
| gauge gates (L12 n1, eps 0.5) | | 4 transverse + 4 longitudinal | vs flat cells of the mapped points |
| gate job | | 1 | anti-Hermiticity, curvature check, geometry integrals |
Continuum targets for each point at cutoffs 9 and 13. GC138's L16 n2 reading point is dropped (cost).

## Cost
Cloud (EX-GC139): ~6 min per L12 n1 sample (5 builds), ~15 min per L16 sample; total ~26 cloud core-h. The PC is
1.7-2.4x slower per core under parallel load -> 45-63 PC core-h. Cap 65, in-run stop 60 (the driver stops when
used + 7 x 1500 s of in-flight work reaches 60). Records are one JSON per job, so the run resumes after a stop or a
reboot. A job that throws (e.g. an edge geodesic that does not converge) is recorded with its error and not retried.

## Gates
- G1 (construction): hop anti-Hermitian <= 1e-12; curvature code vs analytic conformal formula <= 1e-5; continuum
  cutoff 9 vs 13 within 3% or 0.002 absolute; geodesic residual of every kept pair <= 1e-8 (enforced by the
  engine); failed jobs + samples with any incomplete Voronoi star <= 5% at each point (those samples are excluded
  from scoring and counted).
- G2 (exact covariance): every gauge and gaugez job has |F(curved cells) - F(flat cells of mapped points)| <= 1e-5
  at every PV mass, both signs of eps.

## Forecasts (scored)
D = Delta_lattice - T at each point (PV-combined). Covariant model D = da I_R + db I_R2 + dc I_Ric2 (volume fixed,
so no cosmological term; all I = 0 at k = 0). SE from the sample spread.
- F1 (no graviton mass): TT at L12 n0 has |D| <= 3 SE.
- F2 (one covariant action, "one G"): the 3-parameter weighted least-squares fit of the five D values (TT n0, TT and
  conformal at L12 n1 and L16 n1) has chi^2 p-value >= 0.01 (2 dof).
- F3 (continuum-like response, from the EX-GC139 dev look): lattice Delta_conf > 0 by >= 3 SE at both L12 n1 and
  L16 n1, and lattice Delta_TT < 0 by >= 2 SE at L12 n1.

## Readings (not scored)
- Lattice / continuum ratio per point and channel; the effective Newton coefficient Delta_TT / I_R vs T_TT / I_R
  (substrate "G" relative to the continuum one-loop G).
- Newton-only fit D = da I_R (does the data need curvature-squared terms at all?).
- Fitted da, db, dc with errors; noise per sample vs L; dropped far pairs; failed jobs.

## What the outcomes would mean
- F1 + F2 + F3 pass: on random points, the curved spinor vacuum gives the continuum one-loop gravity response plus a
  covariant local correction: one G, no graviton mass, in 2+1D at long wavelength.
- F2 fail with G2 passing: a non-covariant piece survives even with exact cells (it would then come from the random
  cells themselves, not from coordinates).
- F3 fail: the 8-sample dev look was a fluctuation; the lattice response is not continuum-like at these sizes.

## How to run (PI PC, PowerShell, repo root, after pulling this branch)
```
$env:MODELG_WORKERS=8; python src/exgc140_run.py run 60
```
Records go to results/EX-GC140/records/ (small JSON, committed after the run). Scorer and recompute
(`src/exgc140_score.py`, `src/exgc140_recompute.py`, adapted from EX-GC138's) are written after the run, with the
scoring rules above unchanged.

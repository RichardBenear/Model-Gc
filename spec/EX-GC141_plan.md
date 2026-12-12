# EX-GC141 plan: is the 4D random spinor substrate exactly relabelling-invariant? (EXPLORATORY, PI PC)

CVM, our construction. PI 2026-12-12 14:01 UTC: "ok, plan the 4D run." **Not run.** Needs a go-ahead and a cap:
requested **12 core-h on the PI PC** (in-run stop 11; estimate ~8 PC core-h, ~1.5 h wall with 8 workers). Forecasts,
driver `src/exgc141_run.py` and scorer `src/exgc141_score.py` are frozen with this commit.

## Why (paper broadening)
The paper's dynamics claim rests on one mechanism. EX-GC132 found that on the regular counted lattice the vacuum is
not exactly invariant under relabelling of points (residual rho_g 2.4% at s = 1, in the time-space shift couplings),
and that this residual splits GR's constraint sectors into slowly growing modes (EX-GC135: growth ~0.18 s c k up to
k = mu). The argument for a random substrate is that, built from the metric with intrinsic rules, it is invariant
**sample by sample**, so rho_g = 0 and the cause of those modes is gone. That invariance is shown for Hodge forms in
1+1D (EX-GC133 A) and for spinors in 2+1D (EX-GC139/140, exact-geodesic cells). In 4D the only spinor construction
tested (EX-GC137 B1, second-order normal coordinates) was **not** invariant: flat space in wavy coordinates cost
-0.036 +- 0.004 (PV-combined), about 0.35 per flavour, ten times the continuum TT response it would sit beside
(0.00367). This study asks whether the exact-geodesic construction closes that gap in 4D.

What it can and cannot support:
- If it passes, the paper can say "the 4D spinor random substrate is exactly relabelling-invariant (to integration
  error), so the mechanism behind the regular lattice's growing modes is absent". The dynamics on the random
  substrate are still **argued, not computed**, and everything stays Euclidean.
- It does not measure G, a curvature response or any dynamics. It is a construction test.

## Development (before this plan; dev seeds 141700000+, cloud, ~0.5 core-h, records in results/EX-GC141/dev)
`src/exgc139.py` is already dimension-general; in 4D it runs unchanged (Spin(4) lift, 3D facet hulls).
| case (one sample, eps +-0.3 unless noted) | leftover per mass, F(curved) - F(flat of mapped points) |
|---|---|
| transverse (x0 -> x0 + (eps/k) sin k x2), L4 | 5e-8, 1.2e-8 |
| transverse, L5 | 8e-9, -2.8e-8 |
| transverse, L6 (+0.3 only) | 7e-9 to 5e-9 |
| transverse, L4, eps +-0.5 | 1e-7, 5e-8 |
| longitudinal (x2 -> x2 + (eps/k) sin k x2), L4 | 2.0e-5, 1.6e-5 (mass-independent to 3%) |
| longitudinal, L5 | 1.7e-5, 1.8e-5 |
| longitudinal, L4, 48 RK4 steps instead of 24 | 1.2e-6, 0.9e-6 (16x smaller = step^4) |
| GC137 B1 construction, transverse, L4 (24 records) | 0.35 per mass; PV -0.036 +- 0.004 |
So the longitudinal leftover is the geodesic integrator's truncation error, and it is mass-independent, so it cancels
in the Pauli-Villars (PV) sums. Smoke tests of the driver (gate job, one control job) were run into a scratch folder
and are not records.

## Construction and observable
- Engine `src/exgc139.py` (exact Riemann normal coordinate stars by shooting, geodesic edge lengths and directions,
  Spin(4) lift of parallel transport along the edge geodesic), Wilson r = 1, antiperiodic spinors, ln|det| by sparse
  LU (`exgc137.logdet`). Unit density, box L^4, wave n = 1 along x2 (k = 2 pi / L).
- Pure-gauge metrics (exgc137b.Metric): `gauge` = x0 -> x0 + (eps/k) sin k x2 (a shift of one axis that depends on
  another; on an isotropic Euclidean substrate either axis can be called time, so this is the channel where GC132's
  shift deficit sat); `gaugez` = x2 -> x2 + (eps/k) sin k x2 (longitudinal re-spacing, the channel that broke GC138).
- Per sample: Poisson points in the wavy coordinates (same underlying uniform draw for +eps and -eps), curved
  construction with the gauge metric, and the flat construction on the mapped points. D_m = F_curved - F_flat at
  masses 0, 0.6, 0.9, 1.2. Exact invariance means D_m = 0 sample by sample.
- PV combinations: P4 = (1, -2.4, 12.8/7, -3/7) on (0, .6, .9, 1.2) (STr M^0 = M^2 = M^4 = 0, as GC137 B1);
  P3 = (1, -12/7, 5/7) on (.6, .9, 1.2) (STr M^0 = M^2 = 0, the quieter massive-only set).

## Production (seeds in the driver; interleaved so a stop leaves balanced points)
| tag | L | metric | eps | RK4 steps | samples |
|---|---|---|---|---|---|
| T4, T5, T6 | 4, 5, 6 | gauge (transverse) | +-0.3 | 24 | 6, 5, 3 |
| Z4, Z5, Z6 | 4, 5, 6 | gaugez (longitudinal) | +-0.3 | 24 | 6, 5, 3 |
| T4e5 | 4 | gauge | +-0.5 | 24 | 3 |
| Z4n48 | 4 | gaugez, same seeds as Z4 samples 0-2 | +-0.3 | 48 | 3 |
| C4old (control) | 4 | gauge, GC137 B1 engine, T4 seeds 0-1 | +-0.3 | - | 2 |
| gate | 4 | anti-Hermiticity, spin lift, constant metric = old engine | | | 1 |

## Cost
Cloud development (4 jobs at once on 4 cores): one sample (both signs, both constructions, 4 masses) ~100 s at L4,
~250 s at L5, ~570 s at L6 (one dev sample run alone: 286 s per sign, transverse leftover 7e-9 to 5e-9). Total ~8,300 s = ~2.3 cloud core-h.
The PC ran exgc139-type jobs ~3.5x slower per sample than the cloud (EX-GC140), so **~8 PC core-h**, ~1.5 h wall
with 8 workers. Memory is small (largest matrix ~5,200 x 5,200 sparse). Cap 12, in-run stop 11 (the driver stops when
used + 7 x 1000 s of in-flight work reaches 11). One JSON record per job; resumable. A job that throws is recorded with
its error and not retried.
Command (PowerShell, repo root): `$env:MODELG_WORKERS=8; python src/exgc141_run.py run 11`
Then: `python src/exgc141_score.py`. The run could also go in the cloud (~2.3 core-h) if the PI prefers.

## Gates
- G1 (construction): hop anti-Hermitian <= 1e-12; Spin(4) lift consistency <= 1e-10; constant metric: exact
  construction = GC137 B1 engine to <= 1e-9 in ln|det|; largest geodesic shooting residual in production <= 1e-10.
- G2 (samples): a sample with an incomplete Voronoi star in any build, or a failed job, is excluded and counted; at
  most one excluded and at least two scored per point.

## Forecasts (scored; max over every scored sample and both signs of eps)
- **F1 (shift-type relabelling is exact):** T4, T5, T6, T4e5: |D_m| <= 1e-6 at every mass, |P4| and |P3| <= 1e-6.
- **F2 (longitudinal relabelling is exact after PV):** Z4, Z5, Z6: |P4| and |P3| <= 2e-6; |D_m| <= 1e-4 per mass.
- **F3 (the longitudinal leftover is integrator error):** for each Z4n48 sample, the ratio of mean |D_m| at 24 steps
  to mean |D_m| at 48 steps (same points) lies in [8, 32] (RK4: 16).
- **F4 (relabelling residual relative to physics, the GC132 analogue):** rho = max |P4| over T4 and Z4 divided by the
  continuum TT response at L4, eps 0.3 (0.00367, EX-GC137 B1) is <= 1e-3. (Regular lattice, GC132: 0.024 at s = 1;
  GC137 B1 construction: ~10.)
- **C1 (control must fail):** the GC137 B1 construction on T4 seeds 0-1 has mean |D_m| >= 0.05 (dev: 0.35).

## What each outcome would mean (frozen)
- **All pass:** the exact-geodesic spinor construction in 4D is relabelling-invariant sample by sample, in the
  shift-type and longitudinal channels, up to integration error that converges as step^4 and cancels in PV sums.
  GC132's mechanism (rho_g != 0) is then absent on this substrate. Paper wording: "exact relabelling invariance shown
  in 4D; the absence of growing constraint modes on the random substrate follows from it but was not computed."
- **F1 or F2 fail at L6 only:** a size-dependent construction problem (most likely Poisson voids reaching past the
  candidate radius, as in EX-GC140 G1); diagnose before any claim.
- **F3 fails with F1/F2 passing:** the leftover is not pure step error; report it as an unexplained small residual.
- **C1 fails:** the control does not reproduce GC137 B1; stop and check engine versions.

## Not tested here
Diffeomorphisms depending on more than one coordinate (the metric class depends on x2 only; the construction uses
only geodesic quantities, so the argument extends, but it is not tested); Lorentzian signature; the random
substrate's dynamics, G, or curvature response in 4D (EX-GC137 B1: boxes >= 12 needed, out of reach).

## Recompute (separate path, written after the run, before results are reported)
Independent re-scoring from the raw records with separate code, plus a cloud rebuild of one sample per point from its
seed with dense ln|det| (`exgc137.logdet_dense`) at L4 and L5, compared with the PC records (platform recorded).

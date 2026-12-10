# EX-GC134 plan — do GC129's three misses go away on finer grids?

2026-12-10 | EXPLORATORY | Claude | **Plan only, not run.** Needs the PI's go-ahead and a compute cap (requested **8 core-h, cloud**, in-run stop 7.6; or 11 core-h with the optional Phase 3). Forecasts below are frozen with this commit. CVM, our construction. Design, implementation and runs: Claude.

## Summary first

GC129 (PI closed 2026-12-09) built one nonlinear spinor CVM construction and passed 6 of 9 frozen forecasts. The three misses were:

- **P3, one G:** r_G = 0.921 (GR 1, bound ±0.03);
- **N2, wave cost growth:** −2.5% (bound ±2%);
- **S1, grid check:** going from Lt 10 to 12 moved the tensor stiffness by 3.5% and κ_CN by 0.054.

An unscored check at Lt 14 moved all three toward GR (r_G 0.986, growth −1.5%, tensor stiffness 0.19% from the linear engine). This study tests that reading **prospectively**: we freeze forecasts now, then run the same engine, the same design and the same families at **Lt = 16, 18 and 20**, and score them. The GC129 records at Lt 10, 12 and 14 are reused unchanged as the coarse end of the sequence.

**What "converges to GR" can and cannot mean here.** Lt is the number of points per transverse direction in the mapped momentum grid. Refining it removes the **quadrature error** of the transverse momentum sum. It does not remove the **lattice-spacing error** of design A at s = 1 (GC118's covariance errors at s = 1 are about 2%), the finite box Lz = 64, or the q ≈ μ effect (about 5e-4). So the forecasts say two separate things:

1. the quantities **converge** (the grid error shrinks at the expected rate and becomes negligible by Lt 20); and
2. the converged values sit **within the original GR bounds** of GC129 (P3 ±0.03, N2 ±0.02), with whatever is left attributed to s = 1, not to the grid.

## Expected order of convergence (development probe, not the scored quantities)

After the mapping k = u − a sin u (a = 0.9), the transverse sum is the periodic trapezoidal rule in u applied to an analytic periodic integrand. For such sums the error falls **exponentially** in Lt, at a rate set by the nearest complex singularity. Here that singularity comes from the lightest flavour (m = 0.1). A sign that alternates from one grid to the next is common when two complex-conjugate singularities set the rate.

To check this and pick the grids, a cheap probe was run on **uniform-cell** vacuum energies (flat metric, and uniform TT and CN strains of 0.05). These come from the same engine but are not the scored quantities (`src/exgc134_dev.py`, `results/EX-GC134/dev_flatconv*.json`, 0.83 core-h, run before this plan was written). Errors are relative to Lt 40:

| Lt | light flavour, flat | balanced, flat | balanced, CN curvature | balanced, TT strain |
|---|---|---|---|---|
| 12 | −1.3e-4 | 1.2e-3 | −1.5e-1 | 3.8e-2 |
| 14 | −2.9e-5 | 5.0e-5 | 2.0e-2 | −2.3e-3 |
| 16 | −6.6e-6 | −2.9e-5 | −6.1e-4 | 2.6e-3 |
| 18 | −1.5e-6 | 5.3e-6 | −1.5e-3 | 2.2e-4 |
| 20 | −3.6e-7 | 1.3e-7 | 2.2e-4 | −1.3e-5 |
| 24 | −2.1e-8 | 1.8e-8 | −7.4e-6 | 2.9e-6 |

- **The light flavour alone converges cleanly and exponentially.** The error falls by a factor of 4.3–4.4 for every 2 added grid points, which is about e^(−0.74 Lt).
- **The PV-balanced combinations converge at a similar overall rate, but not smoothly.** The sign alternates, and single steps can stall (CN 16 → 18).
- **At Lt 20 the balanced errors are ≤ 2e-4.** At Lt 14 they are 2–5% for the curvature-type quantities. That is about the size of GC129's Lt 12 → 14 shift (r_G moved by 0.065).

**Expected order:** exponential in Lt, error envelope roughly e^(−0.75 Lt), with alternating sign. Polynomial (Richardson) extrapolation in 1/Lt is therefore the wrong model and is not used.

**Frozen extrapolation and uncertainty.** For each quantity X:

- The limit estimate is **X∞ = X(20)**.
- The grid uncertainty is **u = |X(20) − X(18)|**. This holds if each error is at most half the error two grid points coarser. The probe shows a factor of about 4.5 per two points in the envelope, so this has a margin, but single steps are irregular.
- **Reported, not scored:** the Aitken Δ² estimate from Lt 16, 18 and 20, and the full Lt 10–20 sequence.

## Engine, design and families (unchanged from GC129)

- **Engine:** `src/exgc129.py`, with nothing changed:
  - spinor term V_R with symmetric-gauge vierbein and centred-difference spin connection;
  - LNO by cell shape;
  - planar, Lz = 64 real space;
  - mapped transverse grid a = 0.9;
  - reflection (and x ↔ y) reductions checked in GC129's gate G1d.
- **Design:** GC118 design A at s = 1, μ = 0.1, q = 2π/64.
- **Grids:** Lt 16, 18, 20 (new). Lt 10 and 12 come from GC129 production (`results/EX-GC129/records/`) and Lt 14 from GC129's post hoc run (`results/EX-GC129/posthoc_Lt14/records/`), all read unchanged.
- **Core families at each new Lt:** TT, CN, CI and NI at A = 0.05 (static set and stiffness), TT at A = 0.6 (wave growth), plus their uniform-cell (LNO) jobs and the flat reference. These are exactly the jobs of GC129's Lt 14 diagnostic.
- **Optional Phase 3 (Lt 20 only):** gauge shear at A = 0.05 and 0.6, CN and NI at A = 0.6. This re-scores GC129's N1, N3 and N4 on the converged grid, so all nine GC129 quantities would then exist at Lt 20. It also gives the grid trend of the coordinate-freedom residual (GC129 caveat: "its grid trend was not measured").

**Quantities** (as defined in GC129):

- K(Lt): TT LNO stiffness at A = 0.05, per q̂²A²/4;
- κ_X = ΔW_X/ΔW_TT at A = 0.05, for X = CN, CI, NI;
- r_G and γ from the static solve (`exgc129_score.static`);
- g_TT = ΔW_TT(0.6)/(144 ΔW_TT(0.05)).

## Independent cross-check: the linear engine

GC129's G0 reference used the linear-response engine (`exgc116.resp` with GC126's vertex, full 4D mapped Bloch grid, L 20). It gave K_ref = 5.9156e-4. That code path is different from the planar engine: first-order vertex, a z-momentum grid instead of real-space z, and no determinant.

Before production, the same engine is run at L 20 for the three static polarisations (diag(−1,0,0,1), diag(−⅓,−⅓,−⅓,1), diag(1,−⅓,−⅓,−⅓)), giving linear-limit κ_X^lin and r_G^lin, γ^lin. It is **computed after this plan is frozen** (as GC129's G0 reference was), and no planar result at a new Lt exists when it is computed. At A = 0.05 the nonlinear corrections to κ are about 3e-4 (from GC129's NI growth), so planar Lt 20 and linear L 20 should agree to within the grid and Lz errors.

## Gates (before and during production)

| | Pass if |
|---|---|
| G1 | reproducibility on this platform: GC129 gates G1a–c rerun pass at their GC129 tolerances, and three GC129 Lt 14 uniform records (tt, CN, NI, one shape each) recomputed to ≤ 1e-12 relative |
| G2 | linear engine: rerun TT at L 20 reproduces `G0_reference.json` K_ref to ≤ 1e-10 relative |
| G0 | after the Lt 16 TT A 0.05 job: \|K(16)/K_ref − 1\| ≤ 0.01. If this fails, production stops and the study is reported unresolved |

## Forecasts (frozen)

Scored at Lt 20 unless stated otherwise. "Changes" are differences between successive grids.

| | Forecast | Pass if | Confidence |
|---|---|---|---|
| C1 | **the grid error shrinks** | for each of K, r_G, κ_CN and g_TT: \|X(20) − X(18)\| < \|X(16) − X(14)\| | moderate–high (probe: 10–20× smaller, but single steps stall) |
| C2 | **grid check passes on the fine grid** (S1's test, one step finer) | \|K(20)/K(18) − 1\| ≤ 0.005 and \|κ_CN(20) − κ_CN(18)\| ≤ 0.005 | moderate–high |
| C3 | **one G** (P3's bound) | \|r_G(20) − 1\| ≤ 0.03 | moderate–high (Lt 14: 0.986) |
| C4 | **wave cost keeps GR's form** (N2's bound) | \|g_TT(20) − 1\| ≤ 0.02 | moderate (Lt 14: −1.5%; part may be s = 1 error, not grid) |
| C5 | **light bending and clock constraint still hold** (P2, P4) | \|γ(20) − 1\| ≤ 0.03 and \|κ_CN(20)\| ≤ 0.03 | high |
| C6 | **agrees with the linear engine** (independent path) | \|K(20)/K_ref − 1\| ≤ 0.005; \|κ_X(20) − κ_X^lin\| ≤ 0.01 for CN, CI, NI; \|r_G(20) − r_G^lin\| ≤ 0.015 | moderate–high |

**Optional Phase 3 (scored only if run), at Lt 20, with GC129's bounds:**

| | Pass if |
|---|---|
| N1′ | \|R(0.05)\| ≤ 0.05 and \|R(0.6) − R(0.05)\| ≤ 0.02, R = ΔW_gauge/ΔW_TT |
| N3′ | \|ΔW_CN(0.6)/ΔW_TT(0.6)\| ≤ 0.03 |
| N4′ | ΔW_NI(0.6)/(144 ΔW_NI(0.05)) within 1.0454 ± 0.02 |

**Stated expectations, not scored:**

- r_G∞ between 0.98 and 0.995 and γ∞ between 0.99 and 1.01. The shortfall from 1 would be s = 1 lattice error.
- g_TT∞ between −1.5% and −0.5%. A residual of this size would be the s = 1 lattice's own nonlinear error and would not shrink with Lt.
- The gauge residual R stays near 2%, because it is a lattice-spacing effect, not a grid effect.

## Reading the outcomes

- **C1–C6 pass.** GC129's three misses were transverse-grid error. On a converged grid, the construction gives one G and GR's wave growth within the original bounds. The paper's open question closes with a prospective result. What remains is the s = 1 lattice error, measured as X∞ − GR.
- **C1/C2 pass, C3 or C4 fail.** The grid has converged, but the converged value misses GR. The miss is then a property of the s = 1 construction (or of the spin connection's placement), not of the grid. Next would be the s-trend (s = 1/2, about 20× the cost), or the link-transporter form of the connection.
- **C1 or C2 fail.** The grid error is not under control at Lt 20. That would contradict the probe and would need Lt 24 (about 5 core-h more) before anything else is concluded.
- **C6 fails with C1–C2 passing.** The planar and linear engines disagree on the converged answer. That would point to a nonlinear or Lz = 64 effect at A = 0.05, which needs looking into before the paper uses either number.

## Cost and run plan

**Benchmark under parallel load** (this container, 4 workers busy, Linux, Python 3.13.18, numpy 2.5.3, scipy 1.18.1): one transverse grid point of a configuration job takes **1.7–2.1 s** (plan uses 2.0). That matches GC129 production (2.0–2.1 s per point at Lt 12 and 14 under the same load). Reduced grid sizes with reflection and x ↔ y symmetry are 405 / 550 / 726 points at Lt 16 / 18 / 20 (twice that for the gauge family, which has no x ↔ y symmetry). Uniform-cell jobs under load take 13.5 / 19.5 / 29 s.

| Phase | Jobs | core-h |
|---|---|---|
| 0 | gates G1, G2; linear reference (3 polarisations × 6 flavours × 2 momenta, L 20) | ~0.4 |
| 1 | Lt 16 core (5 configurations + 129 uniform), then G0 | 1.6 |
| 2 | Lt 18 and Lt 20 core | 2.2 + 3.1 |
| **Core total** | | **~7.3** |
| 3 (optional) | Lt 20: gauge 0.05, 0.6, CN 0.6, NI 0.6 (+ 96 uniform) | 3.1 |
| **With Phase 3** | | **~10.4** |

- **Requested: cap 8 core-h, cloud, 4 workers, in-run stop 7.6** (core only). With Phase 3: cap 11, in-run stop 10.6. Phase 3 starts only after Phase 2 is complete.
- Wall time on the cloud container is about 2 h (core) or 3 h (with Phase 3).
- On the PI's PC (8 workers), per-core speed has been about 2.4× slower than cloud estimates (GC72). That would be about 17 PC core-h for the core, with about the same wall time. The cap is in core-hours of whichever machine runs it, so the PC would need its own benchmark first.
- The driver, the scorer and a separate recompute are committed before production. The recompute re-solves the PV weights by least squares, does the static solve by GC129's 3 × 3 Lagrange-multiplier route at every Lt, and computes the Aitken estimates.
- Every record carries the platform. Lesson from GC129's post hoc run: thread variables are set before numpy is imported. The driver imports `exgc129`, which does this.

## What this study does not do

- **It does not refine the lattice spacing (s), Lz, or q.** The leftover X∞ − GR is reported as the s = 1 error, not removed.
- **No new construction.** The engine, design and families are those of GC129.
- **Not the other open questions.** Full dynamics, the 4D random spinor substrate, the frame origin and cosmology are not addressed.

## Drift check

This is a numerical tidy-up, not a mechanism step. It is worth running because GC129 is the paper's one-construction result and three of its frozen numbers currently stand as misses. A prospective convergence result turns "grid error (post hoc)" into a scored statement. If it passes, the paper's open-questions list loses this item and the next mechanism question is full dynamics.

## Records and protocol

- Exploratory track. This plan and the `explore/LOG.md` entry are committed before any production run.
- Records go in `results/EX-GC134/records/` and the linear reference in `results/EX-GC134/linear_reference.json`.
- Outputs: gates `gates.json`, scores `EX-GC134_results.json`, recompute `EX-GC134_recompute.json`, note `EX-GC134_note.md`.
- The development probe (`dev_flatconv*.json`) is committed with this plan.
- GC129's registered verdicts are not re-scored. Its P3, N2 and S1 fails stand whatever this study finds.

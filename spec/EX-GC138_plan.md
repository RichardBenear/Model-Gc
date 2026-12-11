# EX-GC138 plan: "one G" from a curved random spinor substrate in 2+1D (EXPLORATORY)

CVM, our construction. PI 2026-12-11 17:11 UTC picked "Plan a 2+1D curved one-G test" (card). **Not run.** Needs a
go-ahead and a cap: requested **8 core-h, cloud** (in-run stop 7.5; estimate ~7). Forecasts below are frozen with
this commit. Development used EX-GC137 B1's cap (dev seeds 1376xxxxx/1377xxxxx; ~1.9 core-h of it).

## Question
On random points with no labels, does the spinor vacuum's response to curved metrics come from **one** covariant
local action (cosmological term + one Newton constant + curvature-squared terms) on top of the exact continuum
one-loop response? If the substrate carried a non-covariant piece (two different "G"s, or a graviton-mass term), the
gravity-wave (TT) and scalar (conformal) channels would need separate coefficients.

## Engine (as developed)
- `src/exgc137b.py` in d = 3: 2-component spinors (Pauli gammas), Poisson points, per-vertex Voronoi stars in
  second-order normal coordinates, edge-averaged weights, symmetric-vierbein frames, Spin(3) lift of the midpoint
  Levi-Civita transport, Wilson r = 1, antiperiodic. ln|det| by sparse LU.
- Metrics (wave along x2, k = 2 pi n/L), both chosen so the **point count and total proper volume never change**,
  which removes the lattice cosmological term exactly and cut per-sample noise 3x in development:
  - tt1: g_xy = h, g_xx = g_yy = sqrt(1 + h^2), h = eps cos(k x2) (det g = 1 pointwise; TT at linear order);
  - conf1: g = exp(2 sigma) I, sigma = eps cos(k x2) - ln I0(3 eps)/3; points mapped by a 1D remap so the density is
    exactly sqrt(g) with the same points.
  - Same points at every eps (fully coupled samples). eps = 0.5. Observable Delta = (F(+eps) + F(-eps))/2 - F(0).
- PV set (fixed from development; the only 4-flavour set tried whose continuum target converges and that keeps a
  light flavour): m 0.3, 0.6, 0.9, 1.2 with c 1, -2, 9/7, -2/7 (STr M^0 = M^2 = M^4 = 0).
- Continuum target T: `src/exgc137c.py`, the continuum curved Dirac operator on the same torus (plane waves in x0,
  x1; pseudo-spectral in x2), cutoffs 9 and 13; development: L12 n1 TT -0.02051/-0.02058, conformal 0.0821/0.0812.
- Geometry: `src/exgc137geo.py` gives I_R = int sqrt(g) R, I_R2, I_Ric2 for each metric (checked against the exact
  conformal-curvature formula to 1e-6; pure gauge gives 0).

## Development numbers (L12, n1, eps 0.5, 8 dev samples, PV set above)
TT: lattice -0.118 +- 0.012 (sd 0.033) vs continuum -0.0205. Conformal: lattice -0.244 +- 0.052 (sd 0.147) vs
continuum +0.082. Geometry: TT I_R -28.0, I_Ric2 8.42 (I_R2 0.71); conformal I_R 103.5, I_R2 370, I_Ric2 138.
So the lattice differs from the continuum by more than the continuum signal itself, with opposite signs in the two
channels: a single Newton-constant shift cannot do that alone, curvature-squared terms are needed. Whether ONE set
of covariant coefficients fits both channels at several k is the open question. Gauge leftover (3D, L12, eps 0.3)
-0.0010 +- 0.0008, i.e. the construction is covariant to well below these differences.

## Production (seeds 138000000 + 1000 L + 10 n + s)
| point | k | samples | channels |
|---|---|---|---|
| L12, n 0 (uniform shear) | 0 | 20 | tt1 |
| L12, n 1 | 0.524 | 30 | tt1, conf1 |
| L16, n 1 | 0.393 | 30 | tt1, conf1 |
| L16, n 2 (reading only) | 0.785 | 15 | tt1, conf1 |
| gate: L12 n1 gauge, eps 0.3 | | 6 | gauge vs mapped flat |
Continuum targets for every point at cutoffs 9 and 13. Cost from development: L12 ~150 s per sample (5 builds), L16
~2.5x. Resumable driver, 4 workers, in-run stop 7.5 core-h, interleaved so that a stop leaves balanced points.

## Gates
- G1: hop anti-Hermitian <= 1e-12; no incomplete Voronoi stars; continuum targets at cutoff 9 vs 13 agree within 3%
  (or 0.002 absolute, whichever is larger); curvature code vs the analytic conformal formula <= 1e-5.
- G2: gauge leftover |mean| <= 0.1 x |lattice - continuum| of TT at L12 n1.

## Forecasts (scored)
Differences D = Delta_lattice - T at each point. Covariant model: D = da I_R + db I_R2 + dc I_Ric2 (volume fixed, so
no cosmological term; TT has I_R2 ~ 0 at k = 0 and all I = 0 at k = 0).
- F1 (no graviton mass): TT at k = 0 has |D| <= 3 SE (and <= 0.1 x |D_TT| at L16 n1).
- F2 (one covariant action, "one G"): the 3-parameter weighted least-squares fit of the five scored D values
  (TT k 0, 0.393, 0.524; conformal k 0.393, 0.524) has chi^2 p-value >= 0.01.
- F3 (the fit is not trivial): the single-coefficient fit D = da I_R (Newton constant only) is rejected (p < 0.01),
  i.e. the data do resolve the curvature-squared terms (if F3 fails, F2 is only weakly informative; reported as such).
- Readings (not scored): lattice Newton coefficient kappa_lat = kappa_cont + da relative to the continuum one
  (absolute "G" of the substrate vs continuum); the n 2 points against the fitted model (higher-order terms); noise
  vs L.

## What the outcomes would mean
- F1 + F2 pass: the random substrate's curved response is one covariant action (one G, no graviton mass) on top of the
  continuum, in 2+1D at long wavelength, with coefficients set by the lattice.
- F2 fail: a non-covariant piece survives on random points; the construction (or its edge-averaging) needs rethinking.

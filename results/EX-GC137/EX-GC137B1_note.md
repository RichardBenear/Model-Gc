# EX-GC137 Stage B1 result: curved metrics on the 4D random spinor substrate (EXPLORATORY, development stage)

CVM, our construction. Plan `spec/EX-GC137B_plan.md`; go-ahead 2026-12-11 16:37 UTC, cap 3 core-h; used ~0.6.
Development seeds only (137800000+); nothing here is a scored test. Status: PI CLOSED 2026-12-11 19:57 UTC.

## Conclusion
The curved machinery works, but the 4D curved measurement (B2 as planned) is **not affordable and would not be
meaningful at the box sizes exact log-dets reach**. I recommend stopping the 4D curved route here and testing
"one G" in 2+1D instead, where long waves fit.

## What was built and checked
- `src/exgc137b.py` curved engine: Poisson points in sqrt(g); per-vertex local Voronoi star in second-order normal
  coordinates (E_i (dx + Gamma(dx,dx)/2)); edge weights averaged over both ends; frames = symmetric vierbein;
  spin transport = Spin(4) lift of polar(E_i expm(Gamma_mid.d) E_j^-1); edge directions symmetrised so the hop is
  exactly anti-Hermitian.
  - Constant metric = Stage A engine to 7e-13 (same edges, same log-dets).
  - Pure-gauge (flat space in wavy coordinates) vs the flat engine on the mapped points, sample by sample, L4,
    eps 0.3: first-order construction off by 0.25-1.2 per flavour; the second-order version cuts this 20-50x, to a
    PV-combined -0.036 +- 0.004 (12 samples).
- `src/exgc137c.py` continuum target: the continuum curved Dirac operator on the same antiperiodic torus (plane waves
  x 3 directions, pseudo-spectral in the wave direction), PV-summed (STr M^0 = M^2 = M^4 = 0).
  - Uniform strain reproduces the exact image sum (0.02365 vs 0.02339 at cutoff 12, converging as 1/cutoff^2).
  - Pure gauge gives 3e-5 (0 in the limit), which also fixes the spin-connection sign.
  - Targets at L4, eps 0.3, k = 2 pi/4: TT 0.00367, conformal -0.1119 (converged to ~1%).

## What the lattice gives (L4, 12 dev samples, 4-flavour PV m 0, .6, .9, 1.2)
| channel | lattice raw | after subtracting lattice vacuum energy x volume change | continuum |
|---|---|---|---|
| TT | 1.58 +- 0.16 | -0.16 +- 0.06 | 0.0037 |
| conformal | -27.6 +- 0.6 | +3.5 +- 0.3 | -0.112 |
| pure gauge | -0.043 +- 0.011 | (no volume change) | 0 |

- The raw curved response is dominated by the lattice's own vacuum-energy (cosmological) term,
  lambda = -0.304 per unit volume, which changes with the proper volume (sqrt g). That term is not universal (it is
  the cosmological-constant problem in lattice form), so it was never expected to match the continuum.
- After removing it, TT and conformal are still 40-30x off the continuum. At L4 the wave has k ~ 1.6 per unit
  spacing (one wavelength ~ 3 edges), where the lattice's higher-curvature (R^2-type) terms are as large as the
  Einstein-Hilbert term, so no G can be read off. This is the box-size problem in the plan, confirmed.
- Noise: a massive-only PV set (m .6, .9, 1.2; STr 1 = M^2 = 0) has 4x less noise than sets with a massless flavour
  (TT sd 0.05 vs 0.21 per sample after subtraction) at similar induced stiffness STr M^2 ln M^2 (0.30 vs 0.35).

## Why B2 in 4D is not worth running
- Long waves need k a <~ 0.5, i.e. L >= 12 (N ~ 20,000 points, matrices 80,000 wide): exact log-dets are out of
  reach, and re-linking flips make the log-det non-differentiable, so the usual stochastic derivative estimators do
  not apply directly.
- Signal grows ~L^2 at fixed mode number while Stage A noise grew ~L^2.5-3; even with the 4x noise cut, a 3-sigma
  TT reading at L12 would need of order 10^3-10^4 samples.

## Recommended next step (needs a go-ahead)
Do the curved "one G" test in 2+1D (3D Euclidean): 2-component spinors, N = L^3, so L 12-16 gives k a ~ 0.4-0.5 with
matrices 3,500-8,200 wide (sparse LU in seconds). The same construction (normal-coordinate Voronoi stars, vierbein
transport, massive PV) carries over, and the continuum target code carries over with Pauli matrices. In 3D the
Einstein-Hilbert action still fixes the ratio between the TT and conformal channels, so "one G" is testable there;
the lattice cosmological term is subtracted using its flat value, as above.

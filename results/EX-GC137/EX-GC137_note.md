# EX-GC137 Stage A result: 4D random spinor substrate (EXPLORATORY)

CVM, our construction. Plan `spec/EX-GC137_plan.md` (frozen, commit dd9f46f, before production). Run 2026-12-11, cloud,
4 workers. Status: PI CLOSED 2026-12-11 19:57 UTC.

## Conclusion
All gates and all four scored forecasts pass. On 4D random points with no labels, the Wilson-Dirac vacuum (with PV
partners) responds to a change of torus shape with no volume-proportional term: the fitted extensive coefficient is
a = (3.2 +- 7.5) x 1e-5, which is 0.4% of the labelled grid's 8.7e-3 and consistent with zero. The labelled
hypercubic grid is off by 38x (L4) to 74x (L5) from the continuum target, growing like L^4, as in 2D. The size of
the random-substrate response agrees with the continuum target within the noise at L4 and L5, but only to about
+-22%, because at L 4-5 the lattice is coarse and the per-sample noise is large and grows with L.

## Numbers (eps = 0.3, PV-combined Delta, target = exact continuum value at the same L)
| L | seeds | random Delta | target | ratio | labelled grid | random / grid |
|---|---|---|---|---|---|---|
| 4 | 42 | 0.062 +- 0.012 | 0.0549 | 1.14 +- 0.22 | 2.375 | 0.026 |
| 5 | 38 | 0.074 +- 0.025 | 0.1058 | 0.70 +- 0.23 | 5.458 | 0.014 |
| 6 | 6 (reading) | 0.10 +- 0.12 | 0.1690 | 0.6 +- 0.7 | 10.872 | 0.009 |

(For a massless field alone the target is 0.596 at every L; the PV partners are not heavy at L 4-6, so they carry
their own finite-size response, which the target includes exactly.)

- Gates G1 (anti-Hermitian 0, random Spin(4) gauge copy 5e-13, sparse vs dense 1e-11, volumes 1e-15, grid sparse vs
  Fourier 5e-13, image sum 7.5e-7) and G2 (zero-weight edges 0 in the gate; max over records within 1e-3): pass.
- S1: Wilson lowest 64 singular values / (2 pi/L) = 1.059, 1.058 (exact grid 1.11): pass.
- S2: naive operator has 96 of 96 low values below half the lowest mode (down to 0.0014): doublers; Wilson none: pass.
- T1: |a| = 3.2e-5 <= 8.7e-4 and random/grid 0.014 <= 0.1: pass.  T2: ratios 1.14 and 0.70 within [0.5, 3]: pass.

## Readings
- Per-sample noise grows fast with L: sd 0.077 (L4), 0.153 (L5), 0.29 (L6), about L^3. This re-linking noise, not
  the lattice algebra, is what limits a sharper continuum test; Stage B will need it reduced (more PV flavours with
  STr M^4 = 0, correlated re-linking, or a different observable) before large L is affordable.
- The run stopped on its in-run limit, so L4 has 42 seeds (planned 80) and L5 38 (planned 40).
- Development change recorded in the plan: the P1 finite-element weight is not the Voronoi weight in 4D (half the
  P1 weights had the wrong sign); the engine uses true Voronoi facet volumes.

## Recompute (src/exgc137_recompute.py, separate path)
Dense log-dets for 2 seeds per L agree to 3e-11; Voronoi volumes from scipy.spatial.Voronoi cells agree to 5e-14;
massive continuum targets by heat-kernel quadrature agree to 1e-10; grid by sparse engine vs Fourier 2e-11.

## Compute
Production 1.27 core-h (records) + up to ~0.05 lost in jobs cut by the stop; development ~0.55; recompute ~0.1.
Total about 1.9 of the 2 core-h cap. Platform in each record (Linux, Python 3.13, numpy 2.5.3, scipy 1.18.1).

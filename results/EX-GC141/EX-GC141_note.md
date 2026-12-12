# EX-GC141 note: the 4D random spinor substrate is exactly relabelling-invariant

2026-12-12 | EXPLORATORY | Claude | [Plan](../../spec/EX-GC141_plan.md) (forecasts, driver and scorer frozen b691684, before any production record) | PI go-ahead on decision card 14:44 UTC ("Run it in the cloud, cap 3 core-h"). Used **2.47 core-h** in production (37 jobs, none failed), plus ~0.5 development before the plan and ~0.2 recompute, all in the cloud. Cloud, Linux, 4 workers, Python 3.13.18, numpy 2.5.3, scipy 1.18.1 (platform in each record). Counted-Vacuum Model (CVM), our construction. Status: done. **PI CLOSED 2026-12-12 17:03 UTC** (Richard: "go ahead and close 141").

## Result first

**All gates, all four forecasts and the control pass.**

- **The 4D random spinor substrate does not care how its points are labelled.** Flat space written in wavy coordinates gives the same vacuum, sample by sample, as flat space in straight coordinates. In the shift-type channel (one axis shifted by an amount that depends on another axis), the leftover is at most 9e-8 per flavour and 1.3e-8 after the Pauli-Villars (PV) sums, at box sizes 4, 5 and 6 and at two amplitudes. The previous 4D construction (EX-GC137 B1), rerun on the same seeds as a control, is off by 0.31 per flavour.
- **The longitudinal channel is exact after the PV sums.** Its leftover is about 2e-5 per flavour, the same at every mass, so it cancels in the PV sums to at most 1.9e-7. Halving the geodesic integration step shrinks it by 17.0-17.2x, as fourth-order Runge-Kutta error should (16x). So it is integration error, not a property of the substrate.
- **Relative to the physics, the residual is negligible.** The largest PV-combined leftover is 5e-5 of the continuum gravitational-wave response at the same amplitude. On the regular lattice the corresponding relabelling residual was 2.4% at s = 1 (EX-GC132), and with the old 4D construction it was about 10 times the signal.

**Reading (frozen form, plan "All pass").** The exact-geodesic spinor construction in 4D is relabelling-invariant sample by sample, in the shift-type and longitudinal channels, up to integration error that converges as step^4 and cancels in the PV sums. The mechanism behind the regular lattice's growing constraint modes (EX-GC132, EX-GC135: a nonzero relabelling residual in the time-space shift couplings) is therefore absent on this substrate. Paper wording: "exact relabelling invariance shown in 4D; the absence of growing constraint modes on the random substrate follows from it but was not computed."

## Scores (registered, not re-scored)

| | Prediction | Result | Verdict |
|---|---|---|---|
| G1 | anti-Hermitian <= 1e-12; Spin(4) lift <= 1e-10; constant metric = GC137 B1 engine <= 1e-9; geodesic residual <= 1e-10 | 6.2e-16; 9.2e-16; 2.3e-13; 1.0e-11 | pass |
| G2 | <= 1 excluded and >= 2 scored per point | no failed jobs, no incomplete stars, nothing excluded | pass |
| F1 | shift-type (T4, T5, T6, T4e5): per flavour <= 1e-6, P4 and P3 <= 1e-6 | per flavour <= 8.7e-8; P4 <= 1.3e-8; P3 <= 3.3e-9 | pass |
| F2 | longitudinal (Z4, Z5, Z6): P4, P3 <= 2e-6; per flavour <= 1e-4 | P4 <= 1.9e-7; P3 <= 5.1e-8; per flavour <= 2.2e-5 | pass |
| F3 | 24-step / 48-step leftover ratio in [8, 32] for each Z4n48 sample | 17.02, 16.98, 17.19 | pass |
| F4 | rho = max P4 (T4, Z4) / 0.00367 <= 1e-3 | 5.2e-5 | pass |
| C1 | GC137 B1 construction: mean per-flavour leftover >= 0.05 | 0.306 | pass |

## Per point (maximum over samples and both signs of eps)

| point | samples | per flavour | P4 (0, .6, .9, 1.2) | P3 (.6, .9, 1.2) | mean cpu per sample |
|---|---|---|---|---|---|
| T4 shift-type, eps 0.3 | 6 | 8.7e-8 | 2.4e-9 | 6.4e-10 | 81 s |
| T5 | 5 | 7.5e-8 | 2.7e-9 | 6.9e-10 | 244 s |
| T6 | 3 | 5.7e-8 | 1.8e-9 | 4.6e-10 | 647 s |
| T4e5 shift-type, eps 0.5 | 3 | 8.4e-8 | 1.3e-8 | 3.3e-9 | 83 s |
| Z4 longitudinal | 6 | 2.2e-5 | 1.9e-7 | 5.1e-8 | 102 s |
| Z5 | 5 | 2.1e-5 | 1.8e-7 | 4.9e-8 | 283 s |
| Z6 | 3 | 2.0e-5 | 1.5e-7 | 4.1e-8 | 764 s |
| Z4, 48 steps (Z4 seeds 0-2) | 3 | ratio 17.0-17.2 smaller | | | 161 s |
| control: GC137 B1 engine | 2 | mean 0.31 | | | |

No dropped geodesics and no one-sided edges in any pure-gauge build. The leftovers do not grow with box size.

## Recompute (src/exgc141_recompute.py; separate path)
Done (~0.2 core-h, cloud). (1) Independent re-scoring of the raw records with separate code reproduces every
maximum in the table (to round-off) and the zero exclusions. (2) Sample 0 of T4, Z4, T5 and Z5 rebuilt from its seed,
with ln|det| by dense slogdet instead of sparse LU: every ln|det| agrees with the record to <= 1.5e-11 and every
leftover to <= 1.7e-11. Shared dependencies: the construction code (exgc139, exgc137b) and the driver's seeds.

## Limits
- Tested: coordinate changes that depend on one coordinate (x2), in a shift-type and a longitudinal form, Euclidean
  signature. Changes depending on several coordinates are not tested; the construction uses only geodesic quantities,
  so the argument extends, but that is an argument.
- This is a construction test. It does not compute the random substrate's dynamics, its Newton constant or its
  curvature response in 4D (EX-GC137 B1: boxes of 12 or more would be needed).
- Exactness is per sample for a given set of points; the physical statement is about the ensemble average, which
  inherits it.

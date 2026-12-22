# EX-GC169 — does the vacuum-made bag weigh what it should? (+ regulator-shift band check) (EXPLORATORY)

2026-12-22 · Claude · plan `spec/EX-GC169_plan.md` (+ pre-run amendment) · ~0.85 cloud core-h of 1.3 · Our construction.
Follow-up of EX-GC167/168. PI CLOSED 2026-12-22 (20:19 UTC, "close 169").

## Result in one paragraph
**Yes, the bag weighs its energy.** Under the counting rules (mass and ring hop weight N, spatial hops N^2, vacuum
referred to the uniform vacuum at the same N), the 12- and 14-site bags change energy under a clock-rate change by
0.998 and 1.002 times their energy (separate recomputation 0.997 and 1.000). That is within ~0.3% of exactly 1,
although most of the bag's mass is vacuum energy and 20% (12 sites) is binding. The binding energy weighs what it
should, to within 1-2% of itself (no Nordtvedt-type gap at this precision). It works the way von Laue's theorem says
it must. Separately, the parts do *not* scale like their energies: in units of the bag's energy the trapped fermions'
part changes by 1.20, the vacuum potential by -0.20, the gradient by ~0. They add up correctly only because the bag sits
at the minimum of its energy under rescaling. **But the regulator check is bad news for the bag.** Scaling the
regulator masses by 0.8 leaves no ring tested (8-18) with a usable vacuum, so there is no bag anywhere. Scaling them
by 1.25 makes the reversed twist several times more costly: only the 8-site ring binds, by 0.18%. The 10-site ring
with the original regulators has the wrong vacuum. So the bag exists only for a narrow window of regulator masses
and ring lengths together. It is a tuned result, not a robust feature of the counted vacuum.

## Part A/B: weight and von Laue
| | 12-site bag | 14-site bag |
|---|---:|---:|
| binding (GC168) | 20.2% | 7.1% |
| energy split: fermions / vacuum potential / gradient (of 8 m_inf) | 0.611 / 0.077 / 0.110 | 0.756 / 0.094 / 0.079 |
| **W = (dE/dN) / E**, fixed profile, delta 0.01 | **0.99833** | **1.00156** |
| recomputation (different spline, Simpson, shooting level) | 0.99708 | 1.00042 |
| W with the profile re-optimized at N = 0.99 / 1.01 | 0.99842 | 1.00163 |
| eta = W - 1; eta / binding fraction | -0.0017; -0.8% | +0.0016; +2.2% |
| parts of dE/dN (in units of E): fermions / potential / gradient | 1.197 / -0.197 / -0.002 | 1.201 / -0.202 / +0.003 |
| von Laue term S = dE[theta(lambda r)]/dlambda / E | +0.0037 | -0.0001 |
| lattice residual W - 1 - S | -0.0054 | +0.0016 |
The continuum identity E_N[theta(r)] = N E_1[theta(N r)] gives dE/dN = E (1 + S). The vacuum potential follows its
continuum scaling (dV/dN = -2V at fixed coordinate profile: -0.162 expected vs -0.164 found on the 12-site ring, in units of m_inf). The
lattice breaks the identity by 0.2-0.5%. The two engines differ by 0.12%, so eta is zero within ~0.3%.

## Part C: regulator masses x 0.8 and x 1.25 (rho 0.868 and 1, N = 8)
| ring | set B x 0.8 | set B (GC166-168) | set B x 1.25 |
|---|---|---|---|
| 8 | stiffness Z(pi) < 0 | wrong vacuum | vacuum ok, binds 0.18% (rho 0.868 only) |
| 10 | Z(pi) < 0 | **wrong vacuum** (minimum at 0.08 pi) | ok, no bag |
| 12 | Z(pi) < 0 | bag 20% | ok, no bag |
| 14 | wrong vacuum (minimum at 0) | bag 7.1% | ok, no bag |
| 16 | wrong vacuum | bag 1.8% | ok, no bag |
| 18 | wrong vacuum | no bag | ok, no bag |
With heavier regulators the cost of the reversed twist, V(0) - V(pi), is 2-6 times larger (12 sites: 5.8e-7 vs 9.9e-8
per ring site), and the trapped fermions can no longer pay for it. With lighter regulators the twist pi stops being a
stable vacuum. The bag needs the reversed twist to be nearly as cheap as the vacuum: it lives next to a vacuum
instability, in a narrow window of regulator mass and ring length.

## Scores (frozen, not re-scored)
| item | result |
|---|---|
| A1 |W - 1| <= 0.02 | **PASS** (0.9983, 1.0016; recompute 0.9971, 1.0004) |
| A2 fixed vs re-optimized W within 1e-3 | **PASS** (9e-5, 7e-5) |
| B1 |S| <= 1e-3 | **FAIL** on the 12-site ring (3.7e-3; its centre twist sits on the profile clamp pi/64, so the optimum is constrained), PASS on 14 (9e-5) |
| B2 residual (reported) | -0.0054, +0.0016 |
| C1 band edges move the forecast way | **FAIL**: lighter regulators remove every bag; heavier ones leave only ring 8 at 0.18% |
| C2 ring 10 (set B) bound | **FAIL**: wrong vacuum |
| G1 new code at N = 1 vs tables | PASS (V 4e-21, Z(pi) 2e-6 / 9e-6, Z(pi/2) 5e-5 / 1e-4) |
| G2 free level scaling | PASS (1.6e-7, 1.8e-7) |
| G3 delta 0.01 vs 0.02 | PASS (1.5e-4, 12-site ring) |
| G4 time order 20 vs 32 | PASS (3.0e-5) |
| G5 GC168 B reproduced at N = 1 | PASS (4e-16) |

## Deviations
- Pre-run amendment (cost): Z_N quadrature 2D order 24 x time order 20 instead of 32 x 32, reduced lapse tables (see
  plan). Two launches of the table jobs ran with the wrong time order because of a default in the command-line
  parser (~0.1 core-h lost, those files deleted, rerun with the registered order). Counted in the cost.
- Part C uses rho = 0.868 and 1 for every regulator set (rho was calibrated only for set B on the 16-site ring).
- Inertia was not measured directly. It is inferred from von Laue's theorem, which needs the bag to be stationary
  under rescaling (B1) and the theory to be Lorentz-invariant (broken here only by the lattice dispersion).

## Limits
As GC167/168. Uniform N only (weight, not a force in a gradient); static; one ring hop rule (weight N, the rule that
passed GC164); time treated as Euclidean and unweighted (energies per coordinate time).

## What it means
The mass mechanism and gravity are consistent: vacuum-made mass, binding included, weighs what it should under the
counting rules, to ~0.3%. This is a positive result for the programme's question (vacuum energy gravitates
universally once referred to the local vacuum). The bag itself is fragile: it needs a narrow, tuned window of
regulator mass and ring length, next to a vacuum instability. I would not build further tests on this particular bag
without a reason for that window.

## Files
`src/exgc169.py` (lapse tables, weights, von Laue, gates), `src/exgc169_band.py` (Part C), `src/exgc169_recompute.py`,
`src/exgc169_score.py`; records `exgc169_tab_*.json`, `exgc169_band_*.json`, `exgc169_weight.json`,
`exgc169_recompute.json`, `exgc169_score.json`. Platform: Linux cloud, Python 3.13.18, numpy 2.5.3, scipy 1.18.1.

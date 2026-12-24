# EX-GC180 T1 — where does the stationary geometry win the sum over geometries?

**PI CLOSED 2026-12-24 16:09 UTC ("close 180"; covers the design notes, T1, T2, R0, R0b, R0c, R0d and the entropy-route note).**

2026-12-24 · EXPLORATORY desk calculation · Claude · Counted-Vacuum Model (CVM), our construction · PI closure pending.
Design note: [spec/EX-GC180_design.md](../../spec/EX-GC180_design.md), test T1. Go-ahead: "yes, go with T1" (Richard,
2026-12-24 13:42 UTC). Compute: seconds, committed GC132/GC124 records only. Code `src/exgc180_t1.py` →
[EX-GC180_T1.json](EX-GC180_T1.json); separate recompute `src/exgc180_t1_recompute.py` →
[EX-GC180_T1_recompute.json](EX-GC180_T1_recompute.json). Cloud, Linux, Python 3.13, numpy 2.x.

## Result first

**If the substrate is summed over with the matter determinant as its only weight, the stationary geometry dominates
on every scale where the CVM's Einstein action is valid, with fluctuations falling as ℓ_P/R.** The CVM's Planck length
sits right at the vacuum's own mass scale, so the two conditions (local Einstein action, classical geometry) switch on
together. There is no regime where the action is Einstein's but geometry is wild, apart from a window of about one
decade above the vacuum's Compton length where the fluctuations are 5–45%.

| Construction A, design A (3 spinor flavours μ, 2μ, 3μ + 3 PV partners) | s = 1 (μ = 0.1) | s = 1/2 (μ = 0.05) |
|---|---|---|
| tensor stiffness a₇₇ = 1/(32πG), ÷ continuum Sakharov (4 tastes) | 1.034 | **1.006** |
| G in lattice units (spacing a = 1) | 32.1 | 132.2 |
| Planck length ℓ_P = √G, in spacings | 5.67 | 11.5 |
| ℓ_P × μ (ℓ_P in units of the lightest vacuum Compton length 1/μ) | 0.567 | **0.575** |
| ℓ_P ÷ heaviest (PV) Compton length 1/(6μ) | 3.40 | 3.45 |
| rms metric fluctuation (tensor), smeared over radius R = 1/μ, 3/μ, 10/μ, 30/μ, 100/μ | 45%, 15%, 4.5%, 1.5%, 0.45% | 46%, 15%, 4.6%, 1.5%, 0.46% |
| R for 1% fluctuation | 80 ℓ_P ≈ 45/μ | 80 ℓ_P ≈ 46/μ |
| geometry-loop correction to 1/G (order of magnitude) | ~3.5% | ~3.5% |

- **ℓ_P is a continuum quantity.** ℓ_P μ changes by 1.4% between the two scales, the same lattice term as the
  stiffness (3.4% → 0.6%). So ℓ_P ≈ 0.58/μ: the vacuum's mass scale *is* the Planck scale, as GC135 said.
- **Fluctuations.** For a Gaussian sum over tensor modes with the measured stiffness, the metric fluctuation smeared
  over a ball of radius R is ⟨h²⟩ = 1/(16π² a₇₇ R²) = 2G/(πR²), so δh_rms = 0.80 ℓ_P/R.
- **Geometry loops.** The induced 1/G is the matter vacuum's 4 × STr m² ln m² = 57 μ². Two graviton polarisations cut
  off near μ would add about 2μ² to it, so the geometry's own loops correct the stationary-point result by roughly
  3.5%. This is the large-N margin. It is an order-of-magnitude estimate, not a calculation.

## What it means for the mechanism

- **Section 1.2 of the design note now has numbers.** Under candidate C (a sum over event histories weighted by the
  matter determinant), deviations from the stationary geometry are suppressed by (ℓ_P/R)² in amplitude squared and
  by ~1/N_eff in the predictions. No relaxation or extra law is needed for the stationary geometry to be what we see on
  large scales.
- **The margin is modest in this toy.** Few vacuum fields give an effective N of about 30 (57 μ² vs 2 μ²). More
  matter species would widen it. The CVM does not predict the ratio of the vacuum masses to the substrate spacing:
  ℓ_P in spacings (5.7 or 11.5) is set by the chosen μ.
- **The local Einstein action and classical geometry arrive together, at R ≳ 1/μ.** Below the vacuum's Compton length
  the induced action is nonlocal, and geometry fluctuates at order one. That is where a substrate rule, not GR, has to
  take over.

## Limits

- **Tensor sector only.** The conformal (scale-factor) sector has the opposite-sign stiffness (GC179, −6). Its
  Euclidean Gaussian integral diverges, so its width is undefined without a contour rotation or real time. This is
  exactly what T2 is meant to probe.
- **Gaussian approximation.** One loop for geometry. Construction A (labelled lattice, Pauli–Villars (PV) partners, local
  normal ordering (LNO)), not the random substrate or the GC174X microstructure.
- **No frozen forecast.** The design note forecast "a few spacings" for ℓ_P without a tolerance. The result, 5.7–11.5
  spacings and 0.58/μ, is a measurement, not a scored prediction.

## Recompute

`src/exgc180_t1_recompute.py` takes the tensor entry straight from the raw records (SVD least-squares PV weights, own
uniform subtraction) and integrates the smeared fluctuation numerically. Agreement with `src/exgc180_t1.py`: a₇₇,
G, ℓ_P μ and δh_rms to ≤ 1e-11 relative. Shared: the raw records. The continuum check (ratio 1.006 with 4 tastes) is an
independent anchor for the normalisation a₇₇ = 1/(32πG).

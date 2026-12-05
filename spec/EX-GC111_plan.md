# EX-GC111 plan — isotropy and one G of the balanced vacuum at μ = 0.05, on the converged grid

2026-12-05 | EXPLORATORY | Claude | PI go-ahead 03:44 UTC ("go ahead with the next step"), after GC110. The step offered was the tensor channels at μ = 0.05 on the a = 0.9 grid. No cap was named, so the default **2 core-h** applies, with an in-run stop at 1.8. Our construction; not LaViolette's Model G and not Chain Theory.

## Why

GC110 showed that the mapped grid a = 0.9 resolves the balanced lapse stiffness at μ = 0.05 by L = 28 (0.015% for spectrum A). GC109's tensor channels at μ = 0.05 used a = 0.8 and were still moving at L = 24. This study recomputes them for spectrum A on the a = 0.9 grid at L = 24 and 28, so that isotropy, one G and Sakharov scaling can finally be scored at μ = 0.05.

## Method

- **Engine unchanged.** `exgc108.job` with smooth = False: uniform, temporal invariants, the three spatial channels and the lapse, |q| = 0.02, centre placement.
- **Spectrum A** (fermions μ, 3μ; complex boson √5 μ), μ = 0.05, a = 0.9, L = 24 and 28. Six jobs.
- The scorer combines records exactly as GC109's scorer does. The μ = 0.1 comparison uses GC108's L = 20 records (a = 0.8), whose grid check passed (0.37%).
- Files: `src/exgc111.py` (run), `src/exgc111_score.py`, `src/exgc111_recompute.py`. The recompute rebuilds the coefficients with explicit tensor contractions and checks the lapse against GC110's records.

## Forecast from existing data (made before the run)

- **Speeds.** Geometric extrapolation of GC109's a = 0.8 sequences (L = 16, 20, 24) gives about 0.991 ([111] ×), 0.992 ([110] +) and about 1.00 ([110] ×).
- **Axial K₊.** The same extrapolation gives about 2.02 × 10⁻⁵, so K₊/μ² ≈ 0.0081. GC108 at μ = 0.1 (L = 20) gave 0.00815.
- **One G.** With GC110's K_N = 1.650 × 10⁻⁴, 2K₊/K_N ≈ 0.2445. At μ = 0.1 (L = 20) it was 0.2454.
- **The forecast is therefore that one G stops approaching 1/4.** It looks set to level off near 0.245, about 2% below GR, once both stiffnesses are in the μ² regime. Both lattice stiffnesses sit above the continuum values (K_N by about 6% at both μ = 0.1 and 0.05), and the excess is not shrinking with μ.

## Scored predictions

| | Prediction | Role |
|---|---|---|
| S1 | **Sound.** (a) The lapse responses reproduce GC110's a = 0.9 records at L = 24 and 28 to ≤ 1e-12 (relative). (b) Every coefficient (K_t, K_s for the three channels, axial K₊, K×, K_N) changes ≤ 0.5% from L = 24 → 28, and every speed ≤ 0.2%. (c) Imaginary parts ≤ 1e-12. | the grid |
| P1 | **Healthy.** All coefficients positive at L = 28. | gate |
| P2 | **Isotropy improves.** At L = 28, \|c − 1\| ≤ 0.012 in all three channels, and each is smaller than at μ = 0.1 (GC108, L = 20: 0.024, 0.016, 0.020). | the anisotropy keeps falling |
| P3 | **One G, sharp forecast.** 2K₊/K_N at L = 28 lies in 0.2405–0.2485 (forecast 0.2445 ± 0.004). Reported alongside: whether it is within GC108's GR band, 0.25 ± 0.025. | the one-G ratio in the μ² regime |
| P4 | **Sakharov scaling.** K₊/μ² and K_N/μ² at μ = 0.05 (L = 28) are each within 3% of their μ = 0.1 values (0.00815 and 0.0664). | the stiffness is in the continuum regime |

**Priors:**
- S1, P1: high.
- P2: moderate to high.
- P3: moderate. It rests on an extrapolation of under-resolved data.
- P4: moderate to high. K_N already passes it, using GC110.

**Reported, not scored:**
- axial polarisation ratio K×/K₊;
- the uniform shear response;
- the μ-exponent of |c − 1| over μ = 0.4 → 0.05.

## Frozen interpretation

- **P1, P2 and P4 pass, and P3 passes.** The balanced vacuum's tensor sector keeps approaching one light cone as μ falls, and its stiffnesses scale as μ². But the one-G ratio settles about 2% below 1/4.
  - That residual is either a lattice correction that falls more slowly than μ, or a real departure from GR's single G.
  - The discriminating test is a direct comparison with the continuum supertrace formula for both K₊ and K_N, and one smaller μ. The gauge identity comes after.
- **P3 fails above the window** (≥ 0.2485). One G is still approaching 1/4, and my plateau forecast was wrong.
- **P3 fails below the window.** A larger deficit. Report it.
- **P2 fails.** The isotropy trend stalls at μ = 0.05. Report its size as a limit of the mechanism.
- **S1 fails.** The tensor channels need L = 32. Report as unresolved.

## Budget

- Measured under 4-way parallel load in GC109: about 630 core-s per full centre job at L = 24. That scales to about 1170 s at L = 28.
- 3 × (630 + 1170) s ≈ 1.5 core-h.
- **Cap 2 core-h**, with an in-run stop at 1.8. L = 28 runs first.

## Limits

- Spectrum A only; spectrum B's tensor channels at μ = 0.05 are not rerun.
- Euclidean only, no gauge identity, one |q|, bosons put in by hand.

# EX-GC111 — isotropy and one G of the balanced vacuum at μ = 0.05 (results)

2026-12-05 | EXPLORATORY | Claude | [Plan](../../spec/EX-GC111_plan.md) (committed before the run). PI go-ahead 03:44 UTC ("go ahead with the next step"), default cap 2 core-h; used 1.64 core-h. Cloud, Linux, Python 3.13, numpy 2.x. Our construction; not LaViolette's Model G and not Chain Theory. **PI CLOSED 2026-12-05 14:54 UTC.**

## Result in one paragraph

**Every scored prediction passes, and the sharp forecast held: one G levels off at 0.245, about 2% below GR's 1/4.**
- **The grid is converged.** On GC110's a = 0.9 grid, every coefficient moves ≤ 0.11% from L = 24 → 28 and every speed ≤ 0.05%.
- **The tensor waves keep approaching light speed.** At μ = 0.05 the off-axis speeds are 0.993–0.995, against 0.976–0.984 at μ = 0.1. The deviation falls as μ^1.45–1.60 over μ = 0.4 → 0.05.
- **The polarisations nearly equalise.** On the axis K×/K₊ = 0.985.
- **Both stiffnesses are in the Sakharov μ² regime.** K₊/μ² and K_N/μ² differ from their μ = 0.1 values by only 0.8% and 0.6%.
- **But the one-G ratio has stopped moving.** 2K₊/K_N = 0.2450 at μ = 0.05, against 0.2454 at μ = 0.1 (L = 20). The forecast, made before the run, was 0.2445 ± 0.004.
  - GC108's rising trend (0.220 → 0.238 → 0.246) was the stiffness entering the μ² regime, not an approach to 1/4.
  - Once both stiffnesses scale as μ², their ratio is fixed. On this lattice it is 0.245, not 0.25.

## Scores

| | Prediction | Measured | Verdict |
|---|---|---|---|
| S1 | (a) lapse = GC110 a = 0.9 records ≤ 1e-12; (b) coefficients L 24 → 28 ≤ 0.5%, speeds ≤ 0.2%; (c) imaginary ≤ 1e-12 | (a) 0 (bit-identical); (b) 0.11%, 0.046%; (c) 3.9e-18 | **pass** |
| P1 | all coefficients positive (L = 28) | smallest 1.97e-5 | **pass** |
| P2 | \|c − 1\| ≤ 0.012 in all three channels, each smaller than at μ = 0.1 | 0.0071, 0.0050, 0.0059 (μ = 0.1: 0.024, 0.016, 0.020) | **pass** |
| P3 | 2K₊/K_N in 0.2405–0.2485 (forecast 0.2445) | **0.2450**; within GR ± 0.025 | **pass** |
| P4 | K₊/μ², K_N/μ² within 3% of μ = 0.1 | 0.00809 against 0.00815 (−0.8%); 0.0660 against 0.0664 (−0.6%) | **pass** |

## Numbers (spectrum A, μ = 0.05, a = 0.9, |q| = 0.02)

| L | [111] × | [110] + | [110] × | axial K₊ / K× | K_N | 2K₊/K_N |
|---|---|---|---|---|---|---|
| 24 | 0.99299 | 0.99530 | 0.99368 | 2.0222e-5 / 1.9912e-5 | 1.6518e-4 | 0.2449 |
| 28 | 0.99294 | 0.99502 | 0.99414 | 2.0216e-5 / 1.9909e-5 | 1.6500e-4 | 0.2450 |

- **GC109's a = 0.8 readings were all biased by the grid.** Its [110] × was 1.001 at L = 24; converged, it is 0.994. All three channels now sit just below 1, and they are nearly equal to each other.
- **Recompute.** A separate analysis (`EX-GC111_recompute.json`) solves the supertrace weights afresh and contracts the tensor kernels with Codex's J-formula instead of `from_inv`. It agrees to round-off.

## What it means

- **Isotropy: the mechanism keeps working.** The balanced counted vacuum's tensor waves approach one light cone in every tested direction and polarisation, with |c − 1| ≈ μ^1.5 and no sign of stalling. At μ = 0.05 the anisotropy is below 0.7%.
- **One G: a residual 2% that does not shrink with μ.** Both stiffnesses have reached the Sakharov regime (each now scales as μ²), and their ratio is 0.245 at both μ = 0.1 and 0.05.
  - Two readings remain open:
    - (1) A lattice correction that the Sakharov regime does not remove: a μ-independent ratio of lattice to continuum stiffness, different for the tensor and lapse channels. For K_N the lattice value is about 6% above Codex's continuum benchmark at both μ.
    - (2) A genuine departure from GR's single G in this induced action, for example from how the lapse family diag(−2, −2, −2, 2) is counted.
  - Which one it is matters for the mechanism goal. If (1), a lattice counterterm or a finer lattice cell fixes it. If (2), this counted vacuum gives gravity with two slightly different couplings.
- **Discriminating test (not planned).** Compute the continuum supertrace integrals for K₊ and K_N directly, with the same Whitney vertices in the p → 0 limit, and compare channel by channel. If the continuum ratio is exactly 0.25, the 2% is a lattice-cell effect. If it is 0.245, it belongs to the induced action itself.

## Files

- `src/exgc111.py` (run → `records/`, `run.log`).
- `src/exgc111_score.py` → `EX-GC111_results.json`.
- `src/exgc111_recompute.py` → `EX-GC111_recompute.json`.

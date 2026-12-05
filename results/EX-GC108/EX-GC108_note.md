# EX-GC108 — a boson–fermion counted vacuum (results)

2026-12-04 | EXPLORATORY | Claude | [Plan](../../spec/EX-GC108_plan.md) (committed before the run). PI go-ahead 22:54 UTC ("go ahead"), cap 2 core-h; used 0.82 core-h. Cloud, Linux, Python 3.13, numpy 2.x. Our construction; not LaViolette's Model G and not Chain Theory. **PI CLOSED 2026-12-05 00:15 UTC.**

## Result in one paragraph

When bosons and fermions balance in the counted vacuum, the cubic lattice's fingerprints fade from the induced gravity as the mass scale falls.
- **The vacuum.** Two Dirac–Kähler fermion seas (masses μ and 3μ) and one complex bosonic form field (√5 μ), with STr 1 = STr M² = 0 and nothing tuned to the lattice.
- **Every stiffness is positive at every scale** (P1 passes).
- **The tensor waves approach light speed in every tested direction and polarisation** (P2 passes). Off-axis speeds go from 0.83–0.90 at μ = 0.4 to 0.93–0.95 at μ = 0.2 and 0.976–0.984 at μ = 0.1. The deviation falls about as μ^1.4.
- **The one-G ratio 2K₊/K_N approaches GR's 1/4:** 0.220, 0.238, 0.246 (P4 passes). A single fermion sea gave 0.11 under both Hodge rules.
- **Two scored predictions narrowly fail.** The stiffness is not yet in the clean μ² regime (P3: K_N/μ² changes 12% against a 10% bound). Codex's smooth placement gives speeds 1.002–1.006, which is 2.4–3.1% from centre sampling against a 2% bound (P5).
- **The registered grid check S1 fails at one point.** At μ = 0.1 the coarsest grid (L = 12) is off by 9%. The L = 16 → 20 check at μ = 0.1 passes (0.37%), and L = 20 reproduces every L = 16 speed to ≤ 0.2% and the one-G ratio to 0.3%. Under the frozen rule S1 failing means "fix before reading", so all readings here carry that caveat.

## Scores

| | Prediction | Measured | Verdict |
|---|---|---|---|
| S1 | (a) mapped a = 0 = GC106 ≤ 1e-12; (b) boson identity ≤ 1e-12; (c) coefficients 12 → 16 ≤ 2% at every μ, 16 → 20 ≤ 1% at μ = 0.1; (d) imaginary ≤ 1e-12 | (a) 0; (b) 0; (c) 12 → 16: 0.10%, 0.82%, **9.1%** (μ = 0.4, 0.2, 0.1); 16 → 20: 0.37%; (d) 4e-18 | **fail** (c, L = 12 at μ = 0.1) |
| P1 | all K_t, K_s, axial K_t, K_N positive at every μ | all positive (smallest 7.4e-5 at μ = 0.1) | **pass** |
| P2 | \|c − 1\| decreases with μ in all three channels, ≤ 0.03 at μ = 0.1 | [111] ×: 0.171 → 0.071 → 0.024; [110] +: 0.101 → 0.046 → 0.016; [110] ×: 0.163 → 0.063 → 0.022 | **pass** |
| P3 | K₊(axial)/μ² and K_N/μ² change ≤ 10% from μ = 0.2 → 0.1 | 9.2% and **12.2%** | **fail** (K_N) |
| P4 | 2K₊₊/K_N = 0.25 ± 0.025 at μ = 0.1 | 0.246 (0.220 at μ = 0.4, 0.238 at μ = 0.2) | **pass** |
| P5 | smooth placement positive, speeds within 2% of centre at μ = 0.1 | positive; 1.0062 / 1.0016 against centre 0.976 / 0.978 (+3.1%, +2.4%) | **fail** |

## Numbers (centre placement, L = 16; L = 20 in brackets at μ = 0.1)

| μ | [111] × | [110] + | [110] × | axial K₊ / K× | K_N | 2K₊/K_N |
|---|---|---|---|---|---|---|
| 0.4 | 0.829 | 0.899 | 0.837 | 1.86e-3 / 1.35e-3 | 1.69e-2 | 0.220 |
| 0.2 | 0.929 | 0.954 | 0.937 | 3.59e-4 / 3.13e-4 | 3.02e-3 | 0.238 |
| 0.1 | 0.976 (0.976) | 0.984 (0.984) | 0.978 (0.980) | 8.14e-5 / 7.78e-5 | 6.62e-4 (6.64e-4) | 0.246 (0.245) |

- **The polarisations equalise.** On the axis, the K× / K₊ ratio goes 0.73 → 0.87 → 0.96. A single fermion sea gives about 0.33.
- **Smooth placement** gives 0.988 / 0.973 at μ = 0.4, 1.011 / 1.004 at μ = 0.2 and 1.006 / 1.002 at μ = 0.1. The gap from centre sampling shrinks: 15–16%, then 7–9%, then 2.4–3.1%. Its stability problem is gone: with a single fermion sea, smooth placement gave × along [110] a negative stiffness, and here every stiffness is positive.
- **Shear sensitivity** (the uniform tensor response) is −2.3e-3, −2.0e-4 and −1.4e-5. It falls about as μ³·⁷, against about 0.8 for a single sea.
- **Stiffness scaling.** K_N/μ² is 0.106, 0.075 and 0.066, and K₊/μ² is 0.0116, 0.0090 and 0.0081. Both are still settling, consistent with lattice corrections of relative size about μ.
- **Recompute.** A separate analysis from the raw records, with explicit supertrace sums and explicit tensor contractions (`EX-GC108_recompute.json`), reproduces every speed and ratio. It fits |c − 1| ∝ μ^1.35–1.44.

## What it means

- **A candidate mechanism for isotropic gravity on a lattice.** The cube's direction dependence, the polarisation split and the placement dependence all live in lattice-scale counting. When bosonic and fermionic counting balance (equal numbers, equal mass-squares), those pieces cancel. What survives is set by long-wavelength modes near the masses, where the cubic lattice looks isotropic and Lorentz-invariant. Every channel tested moves toward one light cone and one G as the masses shrink.
- **One G looks like a consequence, not a tuning.** GR's 1/4 came out within 1.6% at μ = 0.1, trending up toward it. In this normalisation, Newton's potential and the gravitational waves get the same constant from the same vacuum.
- **Caveats.**
  - Euclidean only: no Lorentzian propagator, no lapse–shift gauge identity.
  - One spectrum shape, and three scales on one grid family.
  - The bosons are massive Hodge forms put in by hand.
  - The stiffness has not reached its μ² limit.
  - S1 fails at the coarse grid.
- **For the programme.** This connects the induced-gravity line (GC85–GC102: the counted vacuum gives N its stiffness) with the tensor line (GC103–GC107). With a balanced vacuum, the same counting gives Newton's potential and isotropic waves with one G, in the tested limit.

## Possible next steps (not planned)

- **Push μ down:** μ = 0.05, with grids L = 16/20/24, to see the speeds and the one-G ratio converge and the stiffness reach μ².
- **The gauge identity** (lapse, shift, h₀₀, h₀ᵢ) in the balanced sea, then a Lorentzian continuation.
- **Spectrum independence:** a second spectrum with STr 1 = STr M² = 0 (for example 1 : 2 : √(5/2)) should give the same limits.
- **Where the bosons come from.** In twisted lattice supersymmetry, the Kähler–Dirac fermions come with exactly such bosonic forms.

## Files

- `src/exgc108.py` (run → `records/`, `run.log`; `checks` → `checks.json`).
- `src/exgc108_score.py` → `EX-GC108_results.json`.
- `src/exgc108_recompute.py` → `EX-GC108_recompute.json`.

# EX-GC132 note — dynamic gravity in the CVM: GR's waves and Newton's G come out right, but at finite lattice spacing the Newtonian sector grows slowly

2026-12-09 | EXPLORATORY | Claude | [Plan](../../spec/EX-GC132_plan.md) (forecasts frozen f8adfed; driver, scorer, recompute 74c02e6, before any record) | PI go-ahead on decision card 18:18 UTC ("Run it, cap 8 core-h (cloud)"). Used **7.44 core-h** of 8 (Phase 1 3.30, Phase 2 4.14). 74 records. **PI CLOSED 2026-12-09 20:28 UTC** ("close gc132"). Cloud, Linux, Python 3.13, numpy 2.x (platform in each record). Counted-Vacuum Model (CVM), our construction.

## Result first

**Nine of ten scored predictions pass; D5 fails.** All gates pass.

| | s = 1 (μ 0.1, L 20) | s = 1/2 (μ 0.05, L 28) | GR |
|---|---|---|---|
| radiation G ÷ Newton G (TT residue vs static pull, mean of 2 polarisations) | 1.026 | **1.004** | 1 |
| lapse (N) time stiffness ε_N, per tensor stiffness | 0.0013 | **−0.00004** | 0 |
| tensor wave speed in the x–t plane | 1 (exact by x ↔ t symmetry) | 1 | 1 |
| gauge-identity (relabelling) residual ρ_g | 0.0238 | **0.0054** | 0 |
| extra scalar modes (Newtonian/stress sector) | v = 0.983 ± 0.181i, 0.990 ± 0.141i | 0.996 ± 0.089i, 0.997 ± 0.078i | none |
| extra vector modes (shift sector) | 0.985 ± 0.170i | 0.996 ± 0.085i | none |
| matter coupling to them (S1 weight ÷ TT residue) | 0.113 | 0.054 | 0 |
| GC124-style one G 2K₊/K_N | 0.2447 | 0.2490 | 0.25 |

What this says, plainly:

- **What GR needs, and gets, at low frequency.** An oscillating mass pair radiates tensor waves at light speed. The power matches GR's quadrupole formula with the same G that sets the Newtonian pull: 2.6% high at s = 1, 0.4% at s = 1/2. The clock field N has no dynamics of its own (time stiffness ≤ 0.13% of the tensor's, falling to 0.004%), so N is a constraint, as in GR.
- **What goes wrong at finite spacing.** The counted vacuum is not exactly relabelling-invariant. Its residual ρ_g is 2.4% at s = 1 and 0.54% at s = 1/2, falling as s^2.1 like a lattice (a²) artefact.
  - Stage 0 showed that GR's constraint sectors are fragile: any such residual splits their degenerate light cone. Here the split comes out as **complex pairs in both the scalar and the vector sectors at both scales**: v ≈ 1 ± 0.18i (s = 1) and 1 ± 0.09i (s = 1/2).
  - So at finite spacing the Newtonian and shift parts of the field, which in GR just follow the source, carry slowly growing modes. The growth rate is about 0.18 c k (s = 1), then 0.09 c k (s = 1/2), so it halves when s halves (∝ √ρ_g ∝ s).
- **Where the residual sits.** The mixed time–space (shift) couplings are 7–8% too weak at s = 1 (vector cross term 0.927 of EH, scalar 0.918) and 2% at s = 1/2 (0.982, 0.980). The lapse itself is fine.
- **Continuum limit.** The growth rate ∝ s → 0. With s = (particle mass) × (lattice spacing), a Planck-scale spacing would make it ~10⁻²⁰ of c k, i.e. irrelevant. At the scales we can compute it is not small: per wave period at s = 1/2 the amplitude grows by e^0.56.

**Reading (frozen form):** the counted vacuum reproduces GR's low-frequency dynamics: light-speed tensor waves, quadrupole radiation with Newton's G, and N as a constraint. It does so **only in the continuum limit**. At finite spacing the would-be constraints become weakly growing near-light-speed modes, with rate ∝ (mass × spacing). In mechanism terms, **causal, stable GR dynamics is a consequence of relabelling invariance**, and the counted vacuum has it only up to a lattice artefact. The artefact is in the time–space (shift) couplings.

## Scores (registered, not re-scored)

| | Prediction | Result | Verdict |
|---|---|---|---|
| G0 | Stage 0 controls | EH, Nordström as stated in the plan | pass |
| G1 | identities ≤ 1e-9 / 1e-6 | G1a 7.5e-16, G1b 6.9e-15, G1c 2.5e-16 | pass |
| G2 | 2q vs q changes ≤ 1/3 tolerance | ρ_g 4e-4, ε_N 8e-5, G ratio 5e-4 | pass |
| G3 | L 24 vs L 20, same | ρ_g 1e-4, ε_N 3e-3, G ratio 8e-5 | pass |
| D1 | \|G_rad/G_N − 1\| ≤ 0.05 / 0.03 | 0.026 / 0.004 | pass, pass |
| D2 | \|ε_N\| ≤ 0.05 / 0.02 | 0.0013 / 0.00004 | pass, pass |
| D3 | ρ_g(1/2) ≤ 0.02 and < ρ_g(1) | 0.0054 < 0.0238 | pass |
| D4 | split ÷ √ρ_g in Stage 0 bands (S 0.45–1.61, V 0.27–1.20) | S 1.18 / 1.21; V 1.11 / 1.16 | pass, pass |
| D5 | S1 extra-mode weight ≤ 6ρ_g; S2, V net real-pole weight ≤ 6ρ_g | S1 0.113 ≤ 0.143 (s = 1); **0.054 > 0.032** (s = 1/2). S2, V net 0 (no real extra modes) | pass, **FAIL** |
| D6 | split(1/2) < split(1) | 0.089 < 0.182 | pass |

Not forecast, reported: **every extra mode is complex (growing), at both scales and in both sectors.** Stage 0's random draws gave roughly even odds.

**Why D5 failed.** Matter's coupling to the extra modes falls only as √ρ_g (0.113 → 0.054, ratio 2.1 for ρ_g ratio 4.4), not as ρ_g as the random Stage 0 draws suggested. The CVM's residual has a specific pattern: the time–space cross terms are uniformly weak. With that pattern the extra modes take a larger share of the energy-density response. Its size still goes to zero with s.

## Reported, not scored

- **Full unprojected 10 × 10 response (s = 1).** If every metric component is treated as a substrate variable, with no projection onto conserved sources, the soft would-be gauge (relabelling) directions add more modes: 0.33 (vector), 0.74 ± 0.67i, 0.98 ± 0.19i and 3.01. Their stiffnesses are 0.0013 and 0.0154 of the tensor's. The smaller one is not resolved above the G3 change (0.003), so per the plan these modes are not read further. They show that the soft relabelling modes, if dynamical, are not harmless.
- **The t-reflection-forbidden part of the diagonal kernel** (finite-q hypercubic terms, dropped by symmetry before production) is 2.3e-4 / 2.4e-4 of the kernel scale.
- **Time-domain illustration:** not made. With every extra mode complex, the mode table above says what it would show: the tensor field arrives at light speed, and the Newtonian/shift part carries a slowly growing piece at v ≈ 1. Disclosed as a plan item not done.

## Separate recompute

`src/exgc132_recompute.py` → `EX-GC132_recompute.json`. It uses least-squares PV weights, writes the uniform matrix out element by element, and builds the kernel in a 10-component list. Modes come from the bordered (Lagrange-multiplier) quadratic eigenproblem via scipy; the scorer uses FFT-sampled determinants in a transverse basis. Amplitudes come from the bordered solve.

Agreement: ρ_g and ε_N to ≤ 7e-7 relative; every extra-mode speed to ≤ 5e-8 absolute. G ratios agree to ≤ 2e-7, except C at s = 1/2, which agrees to 1.1e-6: slightly outside the plan's 1e-6 target, from contour round-off, and far below any tolerance. Shared dependencies: the raw records and GC124's L 28 uniform records.

## Deviations and disclosures

- Logged before production: (i) ε_N is normalised by the tensor stiffness, because the plan's denominator is 0 in EH; (ii) k–Q terms are kept only where the exact t-reflection allows them; (iii) the recompute takes residues by contour of the bordered amplitude rather than by partial fractions.
- Jobs ran ~12% slower than the single-process benchmark. In-run stops were not reached.
- The time-domain illustration was not made (see above).

## What this means for the mechanism goal

- This is the first dynamic test of the CVM. The good part is real: the same counted vacuum that gives Newton's pull also gives tensor waves carrying that same G, and a clock field that is a constraint.
- The new lesson is about the substrate. GR's dynamics rest on relabelling invariance, and a regular counted lattice breaks it at order (mass × spacing)². In the dynamics this shows up at order (mass × spacing), as slow growth in the Newtonian/shift sector. That growth is invisible in every static test.
- This supports GC128's direction. A random (Poisson) substrate removed regular-lattice terms by symmetry, and the natural next step would test whether the shift couplings' 2–8% deficit is a regular-lattice effect that a random substrate removes. Stage B (real-time ticks) and Stage C (nonlinear) from the plan remain outlined only.

## Files

`spec/EX-GC132_plan.md`, `src/exgc132_stage0.py`, `src/exgc132.py`, `src/exgc132_score.py`, `src/exgc132_recompute.py`, `results/EX-GC132/records/` (74), `EX-GC132_results.json`, `EX-GC132_recompute.json`, `stage0*.json`, `run1.log`, `run2.log`.

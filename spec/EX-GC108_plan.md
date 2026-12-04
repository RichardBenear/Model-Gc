# EX-GC108 plan — a boson–fermion counted vacuum: does gravity become isotropic when the lattice-scale counting cancels?

2026-12-04 | EXPLORATORY | Claude | Planned at the PI's request ("go ahead and write the plan", 22:31 UTC), following the idea discussed after the GC107 Codex review. **Not run; awaiting PI go-ahead and a cap (2 core-h requested).** Our construction; not LaViolette's Model G and not Chain Theory.

## Why

GC104–GC107 showed that the counted Dirac–Kähler (DK) vacuum on a cubic lattice induces three things GR does not allow:
- a tensor sector whose speed depends on direction and polarisation;
- sensitivity to uniform shear;
- dependence on how the metric is placed inside a cell.

GC107's signed Pauli–Villars sums suggested these come from lattice-scale modes, which are nearly independent of mass. Codex corrected the reading: what was cancelled there is the lattice's uniform shear sensitivity, not covariant vacuum energy.

**Idea.** A *physical* counted vacuum can cancel the lattice-scale part by itself if it contains bosons as well as fermions.
- A DK fermion sea contributes W_F(m) = −ln det(D_g + m) = −½ ln det(Δ_g + m²), with Δ_g = −D_g² = SS† + S†S, the Hodge Laplacian of the same counted operator.
- A real bosonic form field on the same cells, with action φ(Δ_g + M²)φ, contributes +½ ln det(Δ_g + M²) = −W_F(M). This is an ordinary positive-norm boson, so GC107's negative "ghost" weights become integer boson counts.
- If the supertraces vanish (STr 1 = 0 and STr M² = 0, summing fermions minus bosons), the mass-independent lattice-scale piece cancels, and so does its leading mass correction. The tensor response is then dominated by modes with momenta near the masses.
  - If the masses are small in lattice units, those modes are long-wavelength, and at long wavelengths the cubic lattice is isotropic and Lorentz-invariant.
- **Prediction.** As the mass scale μ → 0 (in lattice units), the induced tensor sector approaches one light cone in every direction and polarisation. Its stiffness follows the Sakharov continuum law K ∝ STr M² ln M² ∝ μ².
- **Reading for the mechanism.** Gravity would come only from the imbalance between boson and fermion counting. The parts of the counting that know the cube's axes would cancel out of gravity.

This is related to twisted lattice supersymmetry, which pairs Kähler–Dirac fermions with bosonic forms. Claude has not checked that literature in detail, and nothing here depends on it.

## Spectrum (fixed before the run)

The scale is μ ∈ {0.4, 0.2, 0.1} in lattice units. At each μ:
- **two DK fermion seas** with masses μ and 3μ, weight +1 each;
- **one complex bosonic form multiplet** (two real) with mass √5 μ, weight −2.

STr 1 = 1 + 1 − 2 = 0 and STr M² = μ² + 9μ² − 2·5μ² = 0. The continuum induced stiffness is ∝ STr M² ln M² = (9 ln 9 − 10 ln 5) μ² = 3.68 μ², which is nonzero.

Nothing is tuned to the lattice data. The uniform shear sensitivity is not tuned away (unlike GC107); it is reported. Development showed it falls as about μ⁴ (below).

## Method

- **Engine.** GC106's 4D Euclidean engine with the Whitney rule (`respE`, `pieces`, `Bgen`), run per flavour mass. The combination is linear: Π_c = Σ_i w_i Π(m_i).
- **Small-mass quadrature.** The internal Brillouin-zone sum uses a periodic mapped grid p = u − a sin u per axis, with weight Π(1 − a cos u) and a = 0.8. This concentrates points near p = 0, where small masses need resolution. It reduces to GC106's grid at a = 0 (checked: identical).
- **Observables** at matched |q| = 0.02 (Codex's secant protocol), centre placement:
  - **Temporal coefficient** for any spatial tensor e: K_t(e) = [Π(q along t) − Π(0)]/q². It uses GC104's invariant shortcut: the three invariant tensors E_xx, E_xx + E_yy and E_xy at q along time and at q = 0, then contracted.
  - **Spatial coefficient** K_s along [111] (×) and [110] (+ and ×). Speed proxy c = √(K_s/K_t).
  - **On the axis** ([100]) the speed is 1 by symmetry, so the [100] K_t of + and × is read as the axial stiffness.
  - **K_N** from the lapse family diag(−2, −2, −2, 2), static along x.
- **Smooth placement** (Codex's varying-metric vertex, `cell_builder`) at the main grid: temporal invariants, plus spatial [111] × and [110] ×.
- **Grids.**
  - Main: L = 16, a = 0.8, all μ.
  - Checks: L = 12 at all μ, and L = 20 at μ = 0.1.

## Scored predictions

| | Prediction | Role |
|---|---|---|
| S1 | **Sound.** (a) Mapped quadrature at a = 0 equals GC106 `respE` ≤ 1e-12. (b) Boson identity −ln det(D_g + M) = −½ ln det(Δ_g + M²) on a curved uniform metric, L = 4, ≤ 1e-12 relative. (c) Every combination coefficient (K_t, K_s, K_N; all channels) changes ≤ 2% from L = 12 → 16 at every μ, and ≤ 1% from 16 → 20 at μ = 0.1. (d) Imaginary parts ≤ 1e-12. | the machinery |
| P1 | **Gate: healthy.** At every μ, the combination's K_t and K_s in all tested channels, the axial K_t of + and ×, and K_N are all positive (centre placement). | without this, P2–P4 are not read |
| P2 | **Main test: isotropy emerges as μ → 0.** For [111] ×, [110] + and [110] ×, \|c − 1\| decreases from μ = 0.4 to 0.2 to 0.1, and is ≤ 0.03 at μ = 0.1. | the lattice-scale counting cancels out of the tensor sector |
| P3 | **Sakharov scaling.** K_t([100] +)/μ² and K_N/μ² each change by ≤ 10% between μ = 0.2 and 0.1. | the surviving stiffness is the continuum induced term |
| P4 | **One G.** 2K₊₊([100])/K_N = 0.25 ± 0.025 at μ = 0.1 (GC104's normalisation). | the induced action at O(q²) is Einstein–Hilbert: one Newton constant for potential and waves |
| P5 | **Placement independence.** At μ = 0.1, smooth placement gives positive K_t and K_s for [110] × and [111] ×, and speeds within 2% of centre placement. | Codex's placement effect was lattice-scale too |

Priors:
- P1–P3: moderate, by the continuum argument above.
- P4: low. GC104 and GC106 both gave 0.11 for a single flavour, and the normalisation is inherited.
- P5: moderate.

**Reported, not scored:**
- the uniform TT response of the combination;
- axial polarisation equality;
- the contact/pair split;
- per-flavour coefficients;
- the μ-dependence of |c − 1| (fit to a μ² law);
- the smooth-placement results at μ = 0.4 and 0.2.

## Frozen interpretation

- **P1–P3 pass.** A supertrace-balanced counted vacuum induces an isotropic, continuum-like tensor sector, and the cubic lattice's fingerprints cancel out of gravity. This is a candidate mechanism for why gravity looks smooth and isotropic on a discrete substrate.
  - **P4 passes as well.** The induced O(q²) action is Einstein–Hilbert with one G. Next: the gauge identity with lapse and shift, and the Lorentzian propagator.
  - **P4 fails.** Isotropic waves but a second G, so the scalar/lapse sector needs its own look (for example, which matter species source N).
- **P1 fails.** The balanced vacuum has a wrong-sign term at these masses. Report which, and do not read P2–P4.
- **P2 fails** (the anisotropy does not shrink). The anisotropy is not lattice-scale counting. It survives in the IR, so the counted vacuum on a cubic complex cannot give GR's tensor sector this way. Next: a more symmetric complex.
- **P3 fails with P2 passing.** Isotropy emerges, but the stiffness is not the continuum Sakharov term. Report the scaling.
- **P5 fails.** The placement dependence survives in the IR.
- **S1 fails.** Fix before reading. In particular, if the grid check fails, report the coefficients as unresolved.

## Budget

- Development timing (cloud, 1 core): one flavour job at L = 12 with smooth placement takes 55 s. A job scales as L⁴, and centre-only jobs take about 0.6 of that.
- Main grid: 9 flavour jobs at L = 16, about 26 min. L = 12 checks: 9 jobs, about 5 min. L = 20 check at μ = 0.1: 3 jobs, about 14 min.
- Total about 0.75 core-h, or up to 1.3 under parallel load.
- **Cap requested: 2 core-h** (the exploratory default), with an in-run stop at 1.8.

## Limits

- Euclidean only. There is no lapse–shift gauge identity and no Lorentzian propagator.
- One spectrum shape (ratios 1 : 3 : √5), three scales, and one external momentum.
- The bosons are massive forms with the Hodge Laplacian (all degrees, no gauge structure). Whether a gauge field's ghosts change the counting is not addressed.
- The fermion and boson masses are put in. Their origin, and the sign of the induced G for other spectra, are open.
- P4's normalisation is GC104's.

## Implementation notes (before production, 2026-12-04)

- **Code:** `src/exgc108.py`.
  - `respEw`: GC106 `respE` for one tensor on the mapped grid, with an optional vertex override for smooth placement. It reuses `exgc106` and `exgc106_varying_metric_pilot` unchanged.
  - `job`: per flavour mass. `run`, `checks`.
- **Checks already run** (`results/EX-GC108/checks.json`):
  - (a) mapped grid at a = 0 against GC106 `respE`: 0.0;
  - (b) boson identity on a curved metric: 0.0 relative, with the two sides equal to 15 digits.
- **Development (discarded), grid convergence.** Only the supertrace-balanced *uniform* E_xy response was looked at, which is not scored. No secant of any combination was computed.
  - μ = 0.2: uniform grid (a = 0), L = 12 → 24: −4.61e-4 → −4.09e-4, still drifting. Mapped (a = 0.8): −4.067e-4 → −4.070e-4, converged by L = 16.
  - μ = 0.1: a = 0: −4.44e-5 → −3.33e-5, still drifting. a = 0.8: −2.950e-5 → −2.962e-5, converged at L = 16 to 1e-4 relative.
  - So uniform grids are not usable below μ ≈ 0.4 at these sizes, and the mapped grid is.
  - The balanced uniform shear response falls as about μ⁴ (4.07e-4 → 2.96e-5 from μ = 0.2 to 0.1), against about 0.82 for a single flavour. That is consistent with lattice-scale cancellation.

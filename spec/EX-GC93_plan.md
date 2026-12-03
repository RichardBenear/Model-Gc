# EX-GC93 plan — compact 3D sources in the Dirac–Kähler sea: does the vacuum response forecast a 3D force?

2026-12-03 | EXPLORATORY | Claude | Planned 2026-12-03 at the PI's request ("close 92 and write that plan"). **PI go-ahead 2026-12-03 15:47 UTC ("go ahead an run 93").** Follows the Codex 92 review's next experiment. Our construction; not LaViolette's Model G and not Chain Theory.

## Question

92 showed, prospectively, that the DK vacuum's response predicts the N-mediated force between two planar defects. Planar sources excite only axial modes, and the long-wave stiffness alone did as well as the full kernel.

This study asks the 3D question:
- Take two **compact (point) defects** in a fully 3D N(x, y, z).
- Calibrate each source's 3D charge in isolation.
- Calibrate the 3D vacuum response from the empty sea.
- Does that forecast the N-mediated interaction at several separations, along three directions, in two box sizes, with no fit?

## Setup (frozen)

- **Sea.** The full 3D counted DK field, built cell by cell exactly as 90's `full3`:
  - rule G only (geometric cell rate), m = 0.2;
  - cell weights and mass as in 90–92, vertex LNO subtraction;
  - DK sea only, no scalars.
  - Code: `src/exgc93_sea.py`. Pre-run checks (already done; listed under checks below): its Hamiltonian equals `exgc90.full3` to 0.0, the uniform sea gives E_ren = −1.1e-13, and its Hellmann–Feynman gradient matches finite differences to 3e-9.
- **Field.** N is one value per vertex over all L³ vertices, with its mean held at 1. The energy is minimised exactly over every vertex value. Nothing is restricted to a plane or a radial shape.
- **Boxes.** L = 8 (Hamiltonian dimension 4096) and L = 10 (dimension 8000), both periodic, both cubes.
- **Point defect.** A defect of strength δ at vertex v adds δ·N_c·(−1)^k to the mass of all 8 cells anchored at v. This is 91–92's defect with the plane shrunk to one vertex.
- **Strengths.** Equal source and probe.
  - L = 8: δ ∈ {0.1, 0.05}.
  - L = 10: δ = 0.1.
- **Separations r = probe − source**, in lattice units:

  | Direction | L = 8 | L = 10 |
  |---|---|---|
  | axis (s, 0, 0) | s = 1..4 | s = 1..5 |
  | face diagonal (s, s, 0) | s = 1..3 | s = 1..3 |
  | body diagonal (s, s, s) | s = 1, 2 | s = 1, 2 |

  Controls:
  - exchange: (L − 3, 0, 0) vs (3, 0, 0), in both boxes;
  - rotation: (0, 3, 0) vs (3, 0, 0), at L = 8.

## Step 1: calibration, frozen before any pair job

All calibration goes to `results/EX-GC93/EX-GC93_calibration.json`, which is committed and pushed before pair jobs start. A restart re-reads it.

**C1, vacuum response.**
- For each L, compute the response column a(x) = ∂²E_ren/∂N_x∂N_0 at uniform N = 1 with no defect. Use central differences of the exact HF gradient at ε = 1e-4 and 5e-5, combined by Richardson extrapolation.
- By translation symmetry this one column fixes the whole stiffness matrix A (circulant). Its Fourier transform â(k) is the 3D kernel on every k of the box, not only axial modes.
- Checks:
  - the cubic symmetry of a(x) (axis permutations, reflections) to 1e-8 relative;
  - the agreement of the two finite-difference steps.

**C2, actual-strength charges.**
- Compute q_δ(x) = ∂E_ren/∂N_x at N = 1 with one defect at the origin, for each (L, δ).
- Record the full 3D profile and its sum Q.
- Readings: the weak-limit charge, −4⟨m³/(λ + m²)^{3/2}⟩ on the L³ grid (−0.011887 at L = 8; −0.0083715 at L = 10), against Q/δ.

**C3, precision floor.**
- Use the synthetic prescribed field N = 1 + 0.003 cos(2πx/L) + 0.002 sin(2π(y + 2z)/L), with a pair at r = (2, 0, 0) and (3, 0, 0), δ = 0.05.
- Translate it by three lattice vectors, each paired with the corresponding shift of the field.
- Compute Δ = E(field) − E(N = 1) for the pair, using fsum over eigenvalues and also plain reversed summation.
- ε_Δ = 3 × the largest spread (1e-13 if the spread is 0), ε_F = 2ε_Δ, ε_E = 3ε_Δ. This follows 92's Revision 1.

**Predictions** (from C1 and C2 only, no fit):
- E_pred(r) = −(1/L³) Σ_{k≠0} Re[conj(q̂_δ(k)) q̂_δ(k) e^{ik·r}] / â(k), the mean-zero periodic Green function contracted with the two charge profiles.
- One-site forces along each direction: F_pred(s) = E_pred((s + 1)·u) − E_pred(s·u), for u = (1,0,0), (1,1,0), (1,1,1).
- Tolerances and local allowances, as below, all written into the calibration record.

## Step 2: measurement (independent of the kernel)

- For each configuration (single defect, and each pair), minimise E_ren[N] exactly over all L³ vertex values with the mean fixed.
  - The method is exact HF gradients with A⁻¹ preconditioning (A from C1), stopping when the projected-gradient max-norm is ≤ 1e-10.
  - A⁻¹ affects only speed, not the converged result.
- Δ(r) = E_relaxed(pair) − E_{N=1}(pair). It is the same defects at fixed N, so the direct fixed-N sea exchange cancels exactly.
- E_N(r) = Δ(r) − 2Δ_single.
- F(s) = Δ((s + 1)u) − Δ(su). The single-defect term cancels.
- Restart: L = 8, δ = 0.1, r = (2, 0, 0), started from N₀ = 1 + 0.002 cos(2πx/L).

## Predictions

The tolerance for a predicted quantity X at a point is r·|X_pred| + a·max|X_pred| + ε. The maximum runs over that (L, δ) set's scored points.

| | Quantity | Prediction | Role |
|---|---|---|---|
| P1 | C1 kernel checks: cubic symmetry ≤ 1e-8 relative; two FD steps agree ≤ 1e-6 relative (max norm) | holds | the 3D response is computed correctly |
| P2 | floor ε_F | ≤ 1e-11 | 3D energies resolve the pair differences |
| P3 | convergence: gradient ≤ 1e-10, mean 1 to 1e-13, every run; restart Δ within ε_Δ | holds | stationary, start-independent |
| **P4** | **E_N(r) vs E_pred(r), every scored r with \|r\| ≥ 2, every (L, δ)** | **within tol, r = 2%, a = 0.3%** | **the 3D vacuum response forecasts the 3D interaction** |
| **P5** | **F vs F_pred: axis s = 2..L/2 − 1; face s = 1, 2; body s = 1** | **within tol, r = 3%, a = 0.5%** | **…and its force, along three directions** |
| **P6** | **sign at the P5 points: three labels as in 92** | **resolved attractive everywhere** | **compact like sources attract through N** |
| P7 | exchange (L − 3, 0, 0) vs (3, 0, 0); rotation (0, 3, 0) vs (3, 0, 0) | equal within ε_E | symmetry the sources have |
| P8 | signed residual ρ = E_N/E_pred − 1 at r = (3, 0, 0), L = 8: ratio ρ(0.05)/ρ(0.1) | 0.3–0.7 if both exceed 10ε_E/\|E_pred\| and share a sign; otherwise inconclusive | residual is a higher-order source effect |
| P9 | box dependence: [E_N(r; L = 10) − E_N(r; L = 8)] vs the same difference predicted, δ = 0.1, at the shared r with \|r\| ≥ 2 | within the sum of the two P4 tolerances | the periodic-image forecast is right |

**Why 2% and 3%, not 92's 1% and 1.5%.** The defect strengths are larger: a point defect's charge is that of one vertex rather than a whole plane (Q/δ ≈ −0.014 here vs ≈ −5.8 for 92's planes), so stronger sources are needed for a resolvable signal. 92's residual grew about ∝ δ. I expect the residual here to be under 1% because a point source barely changes N at the probe, but this is a first 3D forecast, so the tolerance is set with margin.

**Control gating** (as in 92):
- A P1 failure invalidates P4–P9 for that box.
- A P2 failure invalidates amplitude scoring where 3ε_F ≥ 10% of |F_pred|. Sign labels are kept.
- A P3 failure invalidates that (L, δ) set.
- A P7 failure invalidates that box's set.

Excluded or unresolved points are listed.

**Readings (not scored):**
- *Long-wave comparator:* the periodic lattice Poisson prediction with 90's K_DK = 4.85851, and with the small-k slope of this box's own â(k), against the full-kernel forecast. This shows whether a 3D test can tell the kernel apart from the stiffness alone, which 92 could not.
- *Inverse-square reading:* add the image correction (the periodic lattice Green function minus the infinite-lattice one, from the same kernel) to E_N, and compare with −Q²/(4πK r). With L ≤ 10 and r ≤ 5 the images are **not** small. So this is reported as a reading only, and no inverse-square law is claimed from this run (Codex).
- The direct fixed-N exchange, from the fixed-N energies, alongside E_N.
- Q/δ against the weak limit.

## Frozen interpretation

- **P4–P6 pass:** the empty sea's 3D response plus each compact source's own charge forecasts the 3D N-mediated interaction and its attractive force, along three lattice directions and in two periodic boxes, with no fit. That connects the vacuum response to a spatial force law for localized defects, in a regime where the images are part of the forecast.
  - An inverse-square claim would still need a box where the images are small: a larger L with a cheaper exact solver, or a registered image-corrected test. Mobile or bound sources come after that.
- **P6 passes but P4 or P5 fails:** the attraction is robust in 3D, but the linear-response forecast misses at these strengths. Diagnose with P8, the strength trend and the direct term.
- **P6 fails:** compact sources do not attract through N in this sea, and the planar result does not carry over to 3D.

## Budget

Measured on the cloud container (one core per job): an exact energy plus gradient takes 5 s at L = 8 and 32 s at L = 10. The plan has 12 configurations per (L, δ): 2 sets at L = 8 and 1 at L = 10, at about 5–7 gradient steps each, plus calibration (4 + 4 gradients, 12 floor energies). That is about 1.0–1.3 core-h. **Cap 2 core-h**, with an in-run stop at 1.8 core-h of CPU. Memory is about 2.5 GB per L = 10 worker; 4 workers fit in 15 GB.

## Checks already run (pre-plan, no interaction computed)

- `exgc93_sea.Sea` Hamiltonian vs `exgc90.full3` at L = 4 with a random N: identical (difference 0.0).
- Uniform sea: E_ren = −1.1e-13.
- HF gradient vs finite differences: agrees to 3e-9.
- Timing as above.
- Single-defect charge sums at L = 8: Q/δ = −0.01390 (δ = 0.1) and −0.01279 (δ = 0.05), against the weak limit −0.01189.

No pair energy has been computed.

## Limits

Small periodic boxes (L = 8, 10; images large); rule G only; one mass (0.2); static N; DK sea only; point mass defects, not particles or knots; the force is an energy difference, not an acceleration; LNO at vertices assumed; G in lattice units.

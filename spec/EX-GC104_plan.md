# EX-GC104 plan — both tensor polarisations from one Hodge operator, in space-only and spacetime counted seas

2026-12-04 | EXPLORATORY | Claude | Planned at the PI's request (decision card 15:09 UTC: "GC104: both polarisations + Hodge sea", after Codex's review `review/EX-GC95-103_codex_review.md`). **PI go-ahead 2026-12-04 15:27 UTC ("go ahead"), cap 2 core-h.** Our construction; not LaViolette's Model G and not Chain Theory.

## Why

GC103 found that the counted Dirac–Kähler (DK) sea gives the + link stretch, travelling along a lattice axis, normal inertia and stiffness. But it moves at 2.7 c and has 0.08 of the N stiffness instead of GR's 1/4. Codex's review adds that its j = 1 pole is a real subthreshold mode at both masses. GC103 tested one polarisation in one direction, with a stretch rule written by hand.

This study does two things.
1. **Part A (diagnosis).** It derives every spatial metric coupling, diagonal (+) and shear (×), from one discrete Hodge operator. It then maps the full 2 × 2 tensor response of the same space-only sea (continuous time, as GC102 and GC103) along four directions. The question is whether the failure is only a wrong speed or also anisotropy and a polarisation split.
2. **Part B (the counted-vacuum test).** It puts time on the lattice like space: a Euclidean 4D DK cochain sea whose metric couplings come from the same Hodge construction in four dimensions. Discrete ticks are the natural form of the event-counting picture (37B). The question is whether a counted vacuum with time counted like space gives light-speed tensor waves in every direction and polarisation, with one G.

## One Hodge operator for every metric coupling (frozen)

Cochains live on the k-cells of the cubic lattice in D dimensions (D = 3 for Part A, D = 4 for Part B), with 2^D cell types per site, as GC90. The metric g is constant inside each D-cube C (cube-centred sampling) and is written g_C = exp(ε c_C e), where e is a symmetric perturbation tensor and c_C is the mode profile at the cube centre.

**Hodge mass matrix M_k.** For constant metric g, the inner product of constant k-forms is G^{ab} = √g × det[(g⁻¹) minors between orientations a and b]. Cube C adds:
- **same orientation (lumped):** G^{aa}(C)/2^{D−k} to each of its k-cells of orientation a;
- **different orientations a ≠ b (constant-form averaging):** G^{ab}(C)/4^{D−k} to every pair of k-cells (I of type a, J of type b) in C.

At flat metric only the lumped part is nonzero and M = 1, which is GC90's flat counted operator. For a diagonal metric only the lumped part appears. Its entry ratio between a (k+1)-cell and a k-cell is 1/a_i², so the uniform + stretch reproduces GC103's rule exactly.

**Counted operator.** In count (orthonormal) variables S_g = M_{k+1}^{1/2} d M_k^{−1/2}. The matrix square roots are expanded to second order in ε (M = 1 + εM₁ + ε²M₂):

S₁ = ½(M₁d − dM₁), S₂ = (½M₂ − ⅛M₁²)d + d(−½M₂ + ⅜M₁²) − ¼M₁dM₁.

The derivatives of G^{ab} at ε = 0 (first and second) are computed exactly with sympy for each orientation pair and stored.
- **Part A (Hamiltonian, continuous time, lapse 1):** H = S_g + S_g† + mΓ with Γ = (−1)^k. The mass carries no metric, as in GC101 and GC103. Response sums are as GC103: Π = E''/s_d, κ_t = Σ2|A₁|²/|Δ|³/s_d.
- **Part B (Euclidean, D = 4, periodic L⁴):** D_g = S_g − S_g† plus mass m. The effective action is W = −ln det(D_g + m), and its second variation is W₂ = −tr[G V₂] + ½ tr[G V₁ G V₁], with G = (D + m)⁻¹ and V₁, V₂ the ε-derivatives of D_g. A static Euclidean response per unit time equals the static energy, so static stiffnesses compare directly with Part A and GC102.

**Momentum space.** Both parts use a Bloch route, built here and not taken from GC90's block route: a flat 2^D × 2^D Bloch matrix H(p), and vertices V₁(p + q ← p) for a plane-wave profile. The cube-to-cell phases come from enumerating the 3^D cells of one cube. Second-order pieces keep only transfer 0 (the ±2q parts average out).

## Modes and directions

- **Part A directions** (k = 2πj n/L, j = 1, 2, 3, plus j = 0): n = [100], [110], [111], [123].
- **TT polarisations:** for unit vectors u, v orthogonal to n, e₊ = (u⊗u − v⊗v)/√2 and e× = (u⊗v + v⊗u)/√2. For [100], u = ŷ and v = ẑ, so e₊ is GC103's mode up to its normalisation √2. Normalisation: e_A : e_B = δ_AB.
- **Response matrices:** Π_AB(k) and κ_AB(k) for A, B ∈ {+, ×}. The cross terms are computed from the polarised sum (e₊ + e×) and its difference.
- **Local normal ordering:** Π_ren,AB(k) = Π_AB(k) − Π_AB(0). Here Π_AB(0) is the uniform response for the same tensors.
- **Estimators:** K_AB is the coefficient of |k|² in a fit of Π_ren,AB = K_AB|k|² + Q_AB|k|⁴ over j = 1–3. The speeds c² are the generalised eigenvalues of K_AB against κ_AB(0). Photon reference: on this lattice the massless DK (p-form) spectrum is ω² = Σ_i 4 sin²(k_i/2), so c_γ = 1 at O(k²) in every direction.
- **Part B:** the Euclidean response D_AB(q) is computed for q = (q₀, 0) and for q = (0, k) along the four spatial directions, with the same spatial TT tensors e_A (for n). The speeds are generalised eigenvalues of the |k|² coefficient against the q₀² coefficient (each fitted over j = 1–3 with q₀ = 2πj/L). For n = [100], the t ↔ x reflection of the hypercubic lattice maps one onto the other for both polarisations, so c = 1 is exact there by symmetry. The test lies in the diagonals, the polarisation split and the coupling G.
- **N stiffness for one-G:** Part A uses GC102's K_N (same space-only sea; GC102 records). Part B computes K_N^(4D) from the same Euclidean sea, using the counted family g₀₀ = e^{2εc}, g_ii = e^{−2εc}, static q along x, and the same fit.
- **Masses and boxes:** m = 0.2 and 0.5. Part A: L = 24 and 32. Part B: L = 16, 24 and 32 (L⁴ momenta, summed in chunks).

## Scored predictions

| | Prediction | Role |
|---|---|---|
| C1 | **Sound.** (a) Flat M = 1 to 1e-14. (b) Uniform + in Part A reproduces GC103's κ_t(0) and Π(0) (after the √2 normalisation) to 1e-10. (c) For uniform +, ×, and in Part B also the lapse family, the perturbative Π(0) matches a ±1e-4 finite difference of the exact energy (exact M(ε), exact square roots) to 1e-6 relative. (d) Hermiticity of H and anti-Hermiticity of D_g to 1e-14. (e) In Part B, t ↔ x for n = [100] equal to 1e-10. (f) Part A's κ from the ω-fit path within 1e-4. | the machinery |
| C2 | **Part A, normal field:** κ_AB(0) and K_AB are positive definite, and Π_ren > 0, for every direction, mass and L | GC103's T2, extended to both polarisations and all directions |
| C3 | **Part A, not GR (forecast from GC103):** every generalised speed exceeds 1.5 at L = 32, and the ratio of largest to smallest speed over the 4 directions × 2 polarisations exceeds 1.05 at both masses | a space-only counted sea gives superluminal, anisotropic or polarisation-split tensor waves |
| C4 | **Part B, main test:** all eight generalised speeds (4 directions × 2 polarisations) equal 1.00 ± 0.05 at L = 32 for both masses, with an L = 24 → 32 change below 2% | time counted like space gives light-speed tensor waves in every direction |
| C5 | **Part B, one G:** K_T/K_N^(4D) = 0.25 ± 0.025 for both polarisations along [100], both masses, L = 32 | one Newton constant for potential and waves |

We hold no strong prior on C4's diagonals or on C5. Hypercubic symmetry makes rank-2 tensors isotropic. It does not make the O(q²) response to a metric perturbation isotropic, because that response is a higher-rank tensor, which may contain invariants such as Σ_μ q_μ² h_μν h_μν.

**Reported, not scored:**
- The raw uniform-shear curvature Π_AB(0) in Parts A and B.
- Part A's static longitudinal (pure-gauge) modes h = k⊗ξ + ξ⊗k, ξ ⟂ and ∥ k, reported as Π_ren(k)/(K_T|k|²) at j = 1 (a static gauge-identity diagnostic).
- Part A's full-kernel pole and residue against the first coupled pair gap at j = 1, for both polarisations along [100] (Codex's construction).
- Part B's q⁴ terms.

## Frozen interpretation

- **C1–C5 pass.** A counted vacuum whose time is counted like its space (one spacetime Hodge operator) gives light-speed tensor waves in every tested direction, with equal polarisations and the same G as the Newtonian potential. The space-only sea of GC102–GC103 fails because time is not counted, not because counting fails. Next steps:
  - continue Part B to Lorentzian signature, and check spectral positivity and the pole residue;
  - the gauge identity with lapse and shift;
  - a radiating source checked against the quadrupole formula.
- **C4 passes on axes only (diagonals or polarisation split off by > 5%).** Hypercubic symmetry does not make the induced tensor sector isotropic at O(k²). The counted DK vacuum then needs further structure (or a different cell complex) to give GR's waves. Report the anisotropy pattern.
- **C4 passes and C5 fails.** Light-speed waves with a different G from the potential. Report the ratio.
- **C3 fails** (the space-only sea is isotropic, or some speed is ≤ 1.5). GC103's single mode was not representative; read Part A's pattern before Part B.
- **C2 fails.** The shear coupling as frozen gives a ghost or an instability; recheck the Hodge construction before reading.
- **C1 fails.** Fix before reading anything.

## Budget

- Part A: 2 masses × 2 L × 4 directions × 4 j × (uniform + fits) on L³ Bloch grids with 8 × 8 blocks. Under 0.1 core-h.
- Part B: about 2 masses × 3 L × (1 time + 4 spatial directions + lapse) × 4 j. Each evaluation is an L⁴ sum of 16 × 16 solves: about 10⁶ momenta at L = 32, estimated 10–30 s. Roughly 0.5–1 core-h, measured in development first.
- **Cap 2 core-h**, with an in-run stop at 1.8.

## Limits

- Linear response; one vacuum (the counted DK sea); lapse 1 and shift 0 in the tensor runs.
- The full constraint system (lapse, shift and the gauge identity) is not solved. The longitudinal reading is a diagnostic only.
- Part B is Euclidean. A pass shows equal time and space stiffness of the induced action at O(q²), not yet a Lorentzian propagator with positive spectral weight.
- The Hodge quadrature (lumped same-orientation, constant-form cross terms, cube-centred metric) is one frozen choice. Another quadrature could move the O(k²) numbers; it would be a separate study.
- Part A's + mode along [100] differs from GC103 at finite k, because the metric is sampled on cubes rather than sites. Only the uniform limit is required to agree (C1b); the K_T difference is reported.

## Implementation notes (before production, 2026-12-04)

- **Code:** `src/exgc104.py`, one Bloch engine for D = 3 and D = 4, written for this study.
  - The flat operator is checked: d² = 0, and dd† + d†d = p̂² exactly (≤ 4e-15), so H(p)² = (p̂² + m²)·1 and the Euclidean propagator is (m − D₀)/(p̂² + m²). No eigen decompositions are needed in the sums.
  - Hodge derivatives G₁ and G₂ (the ε and ε² coefficients) come from sympy for each tensor.
  - Part B uses a faster bilinear route, `respB2`, which shares phases and propagators. It equals the direct route `respB` to 6e-16.
  - Time is axis 3. The lapse family is e_N = diag(−2, −2, −2, +2).
- **C1 in development:**
  - (a) Flat M = 1 exactly.
  - (b) Uniform + at m = 0.2, L = 32 gives Π(0) = −2.839817813347796 and κ_t(0) = 0.054049658494854 (in GC103's normalisation, ×2). GC103's recompute gives −2.839817813347806 and 0.054049658494854505, a difference of about 1e-14.
  - (c) Perturbative uniform Π against the exact energy, using exact M(ε) and exact matrix square roots: ≤ 8e-9 relative for +, × and the 4D lapse.
    - Deviation in the instrument, tolerance unchanged: a 5-point difference at h = 1e-3 replaces the 3-point ±1e-4 difference, whose round-off was about 1e-6.
  - (d) Hermiticity: 0.
  - (e) t ↔ x equality: 3e-14 relative at L = 8.
  - (f) The ω-fit agrees to 1e-9.
  - **Added check (C1g, reported):** at finite wavelength, the Bloch route agrees with an exact real-space calculation (dense M(ε) on the whole L = 4 lattice, 5-point difference in ε). D = 3, at j = 1 along [100] and [110] for both polarisations: ≤ 5e-8. D = 4, at [110] ×: 2.5e-6, limited by the difference step.
- **Shortcut for Part B's time direction and uniform mode.** Spatial reflections and axis permutations fix q = (0, 0, 0, q₀). The response to spatial tensors is therefore a cubic-invariant bilinear form a Σe_ii f_ii + b Σ_{i≠j} e_ii f_jj + c Σ_{i≠j} e_ij f_ij. It is computed from three tensors (E_xx, E_xx + E_yy, E_xy) and contracted with each direction's e₊ and e×. Checked against direct runs for [123] at L = 8, both q₀ = 0 and q₀ = 2π/8: agreement ≤ 2e-15. Part B's [100] spatial stiffness equals its time stiffness by the t ↔ x symmetry (C1e), so it is not run separately. Spatial runs are [110], [111] and [123] at j = 1–3.
- **Normalisation in C5 (clarification, not a change).** GR's 1/4 is for GC103's mode h_yy = −h_zz = ε, that is the tensor √2·e₊. In the normalised basis used here, K_T = 2K₊₊ is compared with 1/4 (equivalently K₊₊/K_N = 1/8).
- **Deviation before production: Part B box sizes.** The measured cost of the fast route is about 46 cpu-s per two-tensor evaluation at L = 16, scaling as L⁴. That puts L = 32 at about 10 core-h, far above the 2 core-h cap, and L = 24 at about 2.5 core-h for Part B alone.
  - Part B therefore runs at **L = 12 and 16**. C4 and C5 are scored at **L = 16**, with C4's box-change clause read as L = 12 → 16. Bounds are not changed.
  - The L = 12 → 16 change may exceed 2% at m = 0.2 (mL = 3.2). Part A keeps L = 24 and 32 as planned.
  - Larger Part B boxes need a higher cap from the PI.
- **Development runs (discarded):**
  - **Part A**, m = 0.5, L = 16 (speeds are generalised eigenvalues of K against κ(0)):

    | direction | K | κ(0) | speeds |
    |---|---|---|---|
    | [100] | K₊₊ = 0.203, K×× = −0.016 | 0.0255, 0.0042 | + 2.82; × imaginary |
    | [110] | K×× = −0.013 | | + 2.51; × imaginary |
    | [111] | | | 1.90 and 1.90 |
    | [123] | | | 0.32 and 2.29 |

  - **Part B**, m = 0.5, L = 12:

    | direction | speeds |
    |---|---|
    | [100] | exactly 1 by symmetry; but for × K and κ are both negative (−0.0125) |
    | [110] | 0.94 and 0.94 |
    | [111] | 0.887 and 0.887 |
    | [123] | 1.64 and 0.75 |

    K_N^(4D) = 4.61; 2K₊₊/K_N = 0.112 along [100].
- **Disclosed before production: C2 is expected to fail, and C4 and C5 are expected to fail.**
  - The × shear along a lattice axis (and along [110] in Part A) has negative gradient stiffness, and in Part B also negative inertia. The exact real-space check (C1g) shows that this is a property of the frozen Hodge quadrature, not a coding error.
  - The frozen reading for C2 applies: the shear coupling as frozen gives a ghost or instability, and the Hodge construction must be revisited before the speeds are read physically. Production still runs and scores every prediction as frozen, so the pattern is recorded.
- **Cost estimate:** Part A about 0.3 core-h; Part B at L = 12 and 16 about 0.5 core-h. In-run stop at 1.8 core-h total.

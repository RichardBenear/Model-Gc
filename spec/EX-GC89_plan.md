# EX-GC89 plan — which Wilson weighting does the counting rule's own geometry pick?

2026-12-03 | EXPLORATORY | Claude | Planned 2026-12-03 03:15 UTC at the PI's request ("yes, write the plan"). **PI go-ahead 2026-12-03 03:15 UTC ("yes, run it"), after Revision 1.** Follows the Codex 88 review's first priority. Our construction; not LaViolette's Model G and not Chain Theory.

## Question

88 showed that two placements of the Wilson on-site weight (A: on the site; B: on the links) leave the attraction but change G about fivefold. The two placements look the same at uniform N. Codex asked for a physical criterion that does not use K. A's Wilson term annihilates a spinor ∝ 1/N and B's annihilates a constant one. Which profile is a "locally constant" spinor in our counting normalisation? Then compute K for the rule that criterion selects.

## Part 1 — derivation (done here, before any K is computed)

**1a. What the lattice amplitude is.** The 37B counting gives a region of firing rate N a clock rate N and a proper spacing 1/N. That is the static metric ds² = N²dt² − N⁻²dx², with lapse V = N and spatial scale W = 1/N. For an isotropic static metric (V, W), the Dirac Hamiltonian acting on the half-density χ = W^{3/2}ψ (ψ the ordinary spinor) is Hermitian in the flat inner product. It reads

  H_χ = √(V/W) (α·p) √(V/W) + V m β

(Obukhov's form; the spatial spin connection, which is α·∇ln W in this frame, is absorbed by the half-density factor). With V/W = N² this is **N (α·p) N + N m β**, the continuum limit of 87's counted hop (link weight N_xN_y, i.e. D H₀ D with D = diag N) and counted mass (N_x). So the counting rule already gives the exact curved-space Dirac operator, provided the lattice amplitude is the half-density χ. That matches the flat canonical anticommutators used for the sea in 85–88. Nothing was tuned for this.

**1b. What "locally constant" means.** A covariantly constant spinor (ψ constant in the local frame) has χ ∝ W^{3/2} = N^{−3/2}. It is neither of 88's profiles (A: N⁻¹; B: N⁰).

**1c. The minimally coupled Wilson term.** The flat Wilson term is (r/2)·a·β·(−∇²) with a the spacing. Covariantly, take the lapse V, the proper spacing a_p = W and the Laplace–Beltrami operator Δ_LB = W⁻³∂(W∂). In half-density form this gives

  H_W = V a_p W^{3/2}(−Δ_LB)W^{−3/2}·(r/2)β = (r/2) β N^{3/2}(−∂ N⁻¹ ∂)N^{3/2}, since V a_p = 1.

On the lattice the counting rule fixes the link weight at N_xN_y. Writing the operator as S(graph Laplacian with conductance w_xy)S with S = N^{3/2} then forces w_xy = (N_xN_y)^{−1/2}. That **fixes the on-site weight** at (r/2)Σ_y N_x^{5/2}N_y^{−1/2}. Call this prescription **C**. It annihilates χ ∝ N^{−3/2}, and at uniform N it gives 88's dispersion and subtraction.

**1d. One family.** 88's A and B and the new C belong to one family, labelled by θ (the power of 1/N in the profile the Wilson term annihilates):

  Wilson on-site weight = (r/2) Σ_y N_x^{1+θ} N_y^{1−θ}, links unchanged.

θ = 0 is B, θ = 1 is A and θ = 3/2 is C. Every θ gives the same uniform physics. Members differ by on-site terms built from ∇N, i.e. curvature-type (non-minimal) couplings of the regulator.

**1e. What covariance does not fix (stated now).** Any curvature coupling of the regulator is also covariant, so covariance plus "minimal coupling" selects C, but "minimal" is a choice. For spinors the properly covariant minimal Laplacian is the Bochner form −D·D, with the spin connection Γ_i = ½α_iα_j∂_j f and f = ln W = −ln N. C is its spin-blind part. The Lichnerowicz form (−D·D + R/4) is the square of the spatial Dirac operator. Both are run as readings:
- **C_S** (Bochner): C plus a spin rotation U = exp(Γ_i) on each Wilson link. For an axial modulation only the transverse links carry it, with ∂_x f taken by central difference at the site.
- **C_L** (Lichnerowicz): C_S plus (r/8)β R_x, with R = −N²(4∇²f + 2|∇f|²) from lattice second and central differences.

This is the induced-gravity analogue of the ξR ambiguity in Sakharov's G.

## Analytic expectation (written before any K for θ ≠ 0, 1 exists)

Expanding the on-site change from A to second order in ε for N = 1 + ε cos kx gives an exact first-order (direct) term, plus second-order terms from the linear vertex ∝ (1 − θ):

  K_f(θ) ≈ K_A + 2(1 − θ²)⟨u₄⟩ + R(θ),  ⟨u₄⟩ = mean of (m + W)/ω over the zone,
  R(θ) = (1 − θ)X₁ + (1 − θ)²X₂, with R(1) = 0 and R(0) = K_B − K_A − 2⟨u₄⟩.

The flat-zone means at L = 32 (computed for this plan; flat dispersion only) are 2⟨u₄⟩ = 1.76703 (m = 0), 1.80447 (m = 0.2) and 1.84525 (m = 0.5). The 2⟨u₄⟩ values for m = 0.2 and 0.5 match Codex's. From 88, R(0) = −0.0332 (m = 0.2) and −0.0565 (m = 0.5).

**Prediction: the minimally coupled regulator reverses the sign.** K_f(3/2) ≈ K_A − 1.25·2⟨u₄⟩ = **−1.870** (m = 0.2), **−1.962** (m = 0.5), −1.791 (m = 0). Then K_tot = 3K_s + K_f ≈ −1.78 and −1.88. The family crosses K_tot = 0 near θ ≈ 1.11–1.12. A (θ = 1) sits just on the positive side.

## Readouts

Everything else is as 88: r = 1, links N_xN_y, mass N_x, filled sea, LNO with the same ε_f(N), K_s frozen in 87, and 88's estimators, interval rule and route 1 (block diagonalisation, ε = 0.01 and 0.02, Richardson).
- θ ∈ {0, 0.5, 1, 1.5, 2}: K_f, K_tot interval, at L = 24 and 32, for m = 0, 0.2 and 0.5. Full axial scans (j = 1..L/2) at L = 32 for θ = 1.5, C_S and C_L; j = 1–4 otherwise.
- C_S and C_L: the same readouts at θ = 3/2.
- Same-mass comparator errors (Codex 88) as well as the pooled interval.
- θ₀ where K_tot = 0 (linear interpolation on the θ grid), per mass.

## Predictions and checks

| | Quantity | Prediction | Role |
|---|---|---|---|
| H1 | θ = 0 and θ = 1 reproduce 88's B and A K_f, L = 32 | 1e-8 relative | code path |
| H2 | uniform-N spectrum, every θ, C_S, C_L vs the formula | 1e-12 | same uniform physics (Γ = R = 0 at uniform N) |
| H3 | on a smooth 3D profile (L = 8, N = 1 + 0.1 Gaussian, width 2), each θ-rule's Wilson operator on N^{−θ}·(any spinor) | ≤ 1e-12 | annihilation property (1b–1d) |
| H4 | spin connection: Σ_i α_iΓ_i = α·∇f, matrix identity | 1e-14 | convention of 1e |
| H5 | route 1 vs route 2 (88's exact perturbation), θ = 1.5, m = 0.2 and 0.5, j = 1–4, L = 16 | 1e-7 absolute | numerical check for C |
| H6 | LNO remnant a/\|ε_f″\|, θ = 1.5, L = 32 | ≤ 1e-4 | locality |
| **H7** | **K_f(3/2)** | **−1.870 ± 0.15 (m = 0.2), −1.962 ± 0.15 (m = 0.5)** | **the expansion above** |
| **H8** | **sign of K_tot(3/2)** | **negative (whole interval below 0), m = 0.2 and 0.5** | **the physical question** |
| H9 | massless G3 repair: route 2 with the four p = 0 zero modes handled by degenerate perturbation theory (negative eigenvalues of the ε²-order effective 4×4 Hamiltonian: direct ε² terms plus second order through the linear vertex), against route 1, m = 0, θ = 0 and 1, j = 1–4, L = 16 | 1e-7 absolute | Codex 88 item 3 |
| — | K_f and K_tot for C_S and C_L; θ₀; smallest axial mode for θ = 1.5, C_S, C_L | reported, sign not predicted | the ξR spread |

The ± 0.15 in H7 covers the unknown split of R(θ) between X₁ and X₂ (weights −0.5 and 0.25 at θ = 3/2).

## Frozen interpretation

- **H8 holds (K_tot(C) < 0)**, and C_S and C_L are also negative: the minimally coupled counted fermion makes the uniform N state unstable to long-wave static variations (87 Rev 1 §7). It does not attract. 85–88's attraction then depends on a non-minimal curvature coupling of the regulator, which A and B carry implicitly. The record would say that the attraction's **sign**, not only its size, is set by regulator curvature couplings that counting and covariance leave open. For the mechanism line this counts against "G induced by the counted vacuum" unless a rule fixes that coupling.
- **H8 holds but C_S or C_L is positive:** the sign depends on how the regulator couples to curvature. Report a conditional G for each and the coupling at which it changes sign.
- **H8 fails (K_tot(C) > 0):** the expansion is wrong. Report the measured value; C becomes the derived candidate with a conditional G.
- If H1–H6 fail, nothing is interpreted until the code is fixed (deviation recorded). H9 is a repair of 88's check and does not affect the reading.

## Budget

88 used 825 CPU-s for 2 rules × 3 masses. This run has 7 rules (5 θ values, C_S, C_L), with full scans only for 3 of them. Estimate about 0.8 core-h in the cloud. **Cap 2 core-h**, with an in-run stop that writes partial results at 1.8 core-h of process CPU (lesson from 84).

## Limits

Free fields, one loop, static N, r = 1. The θ family and the two spinor Laplacians do not exhaust the possible regulator couplings. The derivation assumes the 37B metric (V = N, W = 1/N) and the half-density identification in 1a. LNO is assumed. No force is measured.

---

## Revision 1 (2026-12-03, after `review/EX-GC89_plan_codex_review.md`; before any run)

Codex recommended revising the spin connection and the independent check before running. The θ family, the masses, LNO, K_s, the estimators and the H7 forecast values are unchanged. This revision supersedes the parts of the original that it changes.

**R1. What C is (wording).** C is the *componentwise Laplace–Beltrami candidate in the chosen frame*. It is not the unique minimally coupled spinor regulator. 1a constrains the first-order hop only. The Wilson term is an extra second-order regulator, and the continuum Dirac Hamiltonian does not fix its placement. H3 is an algebraic check of the spin-blind construction: it holds for every θ and cannot select one. C_S (with spin transport) and C_L are the candidates that test spin.

**R2. Spin connection (corrects 1e).** The printed Γ_i = ½α_iα_j∂_j f wrongly included j = i. Corrected and frozen:

  Γ_i = ¼ Σ_j [α_i, α_j] ∂_j f,  f = −ln N.

This is anti-Hermitian, has Σ_i α_iΓ_i = α·∇f, and vanishes for the longitudinal direction of an axial profile. **Link convention:** the Wilson link term is −(r/2)β N_xN_y ψ_x† U_{x,x+î} ψ_{x+î} + h.c., with U_{x,x+î} = exp(Γ_i at the link midpoint) carrying the spinor at x+î into the frame at x, and U_{x+î,x} = U_{x,x+î}†. For an axial profile the transverse midpoints are at the site, and ∂_x f is a central difference. The on-site part is that of C (θ = 3/2). C_L adds (r/8)β R_x, with R = −N²(4∇²f + 2|∇f|²).

New operator checks (all before any spin-variant result is interpreted):
- **H4′:** Σ_i α_iΓ_i = α·∇f and Γ_i† = −Γ_i, to 1e-14.
- **H4a:** reverse transport is the adjoint of forward transport, and the Wilson matrix is Hermitian, to 1e-14.
- **H4b:** under a random local spin-frame change G_x ∈ SU(2) (the spin representation), with ψ_x → G_xψ_x and U_xy → G_xU_xyG_y†, the full 3D L = 6 Wilson operator is a unitary conjugate of the original. The eigenvalues agree to 1e-12, and the transformed operator equals G H G† entrywise to 1e-12.
- **H4c (curvature sign and R/4):** on a smooth manufactured axial profile, apply second-order finite differences of the spatial Dirac operator squared (with Γ) and of −D·D + R/4 to a smooth test spinor. Their difference must fall as h² over h = 1/8, 1/16, 1/32 (fitted order 2 ± 0.2). A wrong sign or factor would leave an O(1) residual.

**R3. Independent comparator (replaces H5).**
- **θ family:** route 2 uses *exact* vertices, not 88's finite-amplitude shortcut (C is not quadratic in ε). For each on-site bond g = N_x^a N_y^b with a = 1 + θ and b = 1 − θ:
  - g′ = a c_x + b c_y;
  - g″ = a(a−1)c_x² + 2ab c_x c_y + b(b−1)c_y².
  Links and mass are as in 88. **H5:** route 1 vs route 2, θ = 1.5, m = 0.2 and 0.5, j = 1–4, L = 16, 1e-7 absolute.
- **C_S and C_L:** each gets an independent small-box check of its *subtracted nonuniform* response. **H5s:** the block route (axial shortcut) vs a full 3D real-space build at L = 8, j = 1. The 3D build constructs U on every link from the general 3D ∂f, and adds R from 3D differences. It must agree to 1e-7 for m = 0.2 and 0.5. H2 alone cannot see terms that vanish at uniform N.

**R4. Forecast and θ dependence.**
- **H7** stays a frozen forecast with a ±0.15 exploratory tolerance. The endpoints fix only X₁ + X₂, so the tolerance is not a bound they imply.
- **θ quadratic:** at fixed massive mode, Π(θ) is exactly quadratic in θ. Fit a quadratic per estimator through the predeclared θ = 0, 1, 2. Report the held-out residuals at θ = 0.5 and 1.5, and the root θ₀ of K_tot(θ) bracketed by the estimator spread. This replaces linear interpolation. It applies to the spin-blind family only; C_S and C_L are separate operators. No crossing is interpolated between them.

**R5. Outcome wording (replaces the frozen interpretation's first bullet).**
- **Instability:** an interval entirely below zero means the uniform reference can lower its energy through a long-wave static variation under that prescription. It does not predict a repulsive force or the new equilibrium.
- **Unresolved:** an interval that spans zero leaves the sign undecided.
- **A sign reversal** under C, or under a validated C_S or C_L, is recorded as follows. Models with identical uniform fermion physics give opposite static stiffness under different geometric extensions of the regulator. That is a result even if none is selected. Saying the counting substrate selects one would need a separate physical statement about how it transports spin and why its regulator has that curvature coupling. GC89 does not supply that.
- **H6 fails:** check a larger box (L = 40) and the fits before reading it as non-locality.

**R6. Massless repair (H9, kept separate).** The zero subspace at p = 0 is handled by a second-order effective Hamiltonian. That includes the direct ε² terms and mixing through the linear vertex with all nonzero bands (occupied and empty), and its negative eigenvalues are filled. Normalisation is verified against the finite-amplitude sea at +ε and −ε (ε = 0.01) before the comparison. Massive classifications are reported independently of H9.

**Budget:** unchanged. The extra checks are small (L ≤ 16 or full 3D at L ≤ 8). Cap 2 core-h, in-run stop at 1.8.

# EX-GC129 plan — one nonlinear spinor construction: clock slowing, attraction, coordinate freedom and waves together

2026-12-09 | EXPLORATORY | Claude | **Plan only, not run.** Needs the PI's go-ahead and a compute cap (requested **6 core-h, cloud**, in-run stop 5.6). Forecasts below are frozen with this commit. Stage 0 (a paper check, seconds) is done and committed. CVM, our construction.

## Summary first

The Counted-Vacuum Model (CVM) has two vacuum designs that each passed part of the programme:

- **Hodge-coupled fermions** (the vacuum used in GC127 Stage 2c) have a full nonlinear definition. With number = volume and local normal ordering (LNO, GC86), they gave coordinate freedom at large amplitude and GR-shaped wave cost. But they carry a ghost (negative-norm graviton partner, GC114/115).
- **Spinor-coupled fermions with heavy Pauli–Villars (PV) partners** (GC116–118, consistent vertex GC126) are ghost-free and gave linearised GR with one G (GC118, GC124, GC127 Stage 1). But the spinor term V_R was defined only to first order in the metric, so nothing nonlinear could be tested with it.

This study gives the spinor term a **nonlinear definition** (vierbein and spin connection built from each cell's metric) and then runs **every test in one engine, with one operator, one design, one grid**:

1. **Clock slowing and attraction** (static, linear order): clocks slow near a positive mass, light-bending exponent γ = 1, one G for clocks and waves.
2. **Coordinate freedom** at large amplitude: a pure coordinate change costs nothing.
3. **Waves**: the tensor-wave cost keeps GR's form at large amplitude.
4. **Static nonlinear structure**: two static deformations whose exact Einstein–Hilbert (EH) cost is known at all amplitudes, one of which must cost **exactly zero** (the clock acts as a constraint) and one of which must grow by a specific factor (**1.045** at amplitude 0.6).

All of them are scored against exact EH numbers computed in advance (Stage 0).

## The nonlinear spinor operator

**Continuum fact it is built on.** Write the 16 Dirac–Kähler (DK) components of a cell as a 4 × 4 matrix Φ with a left (spinor) index and a right (taste) index. The Hodge-coupled operator transports **both** indices with the Levi-Civita spin connection ω. A spinor-coupled operator transports only the left one. The difference is exact and algebraic (no derivative acts on Φ):

D_spin[g] = D_Hodge[g] + V_R[g], V_R = ½ Σ ω_abc(e) L^a R^{bc},

where L^a and R^{bc} are the left and right Clifford actions of GC116 (L_μ = E_μ + E_μᵀ, R_μ = (E_μ − E_μᵀ)Γ), and ω_abc are the frame components of the spin connection. V_R is linear in ω **at fixed vierbein**; all nonlinearity sits in ω(e) and e(g). So the nonlinear definition needs only an exact lattice vierbein and spin connection.

**Lattice definition (frozen):**

- **Vierbein.** Symmetric gauge in each cell: e_c = g_c^{1/2} (matrix square root of the cell's metric). This is the gauge the linear vertex already used.
- **Spin connection.** Ricci rotation coefficients ω_abc = ½(C_abc − C_bca + C_cab), with anholonomy C^c_ab = e_a^μ e_b^ν (∂_μ e^c_ν − ∂_ν e^c_μ). Everything is evaluated at the cell centre: e and e⁻¹ from the cell itself, ∂_μ e as the centred difference (e_{c+μ̂} − e_{c−μ̂})/2. At first order this is exactly ω_μab = ½(∂_b h_aμ − ∂_a h_bμ), placed as GC126's consistent vertex i sin(t_b) e^{iΣt/2}.
- **Placement.** V_R acts on the half-density (orthonormal) components ψ = M^{1/2} φ, with M the Whitney Hodge mass matrix and the symmetric square root. The cochain components are interpolated to the cell centre with the same (1 + e^{ip})/2 averaging as GC126. The full operator is D_on = S d S⁻¹ − (S d S⁻¹)† + V_R + m, S = M^{1/2}; sign and normalisation of V_R as `exgc116.SIGN`.
- **Properties, from the construction.** V_R vanishes exactly for a constant metric, so every uniform (cell-shape) term, and therefore LNO, is unchanged from the Hodge vacuum. V_R is anti-Hermitian for any real ω. Its flat-vacuum tadpole vanishes to every order (a rank-3 invariant tensor of the hypercubic group would be needed), so the earlier linear-response results change only through the first-order vertex.

**Why the site form and not compact link transporters.** A natural alternative puts the spin connection on links as Spin(4) transporters exp(¼ ω_μ R) acting on the taste index in each hop. It differs from the site form only at O(ω² a²). The site form is the exact transcription of the continuum identity above and reduces to the vertex that GC126 already validated, so it introduces nothing new. The link form is the fallback if N1 (coordinate freedom) fails: link transporters make local frame rotations an exact lattice symmetry, and the pure-gauge test is exactly where a frame-rotation defect would show.

## LNO or a random substrate?

**This study uses LNO by cell shape** (each cell's uniform-metric vacuum subtracted, as in GC127). Reasons:

- GC128 showed, in 1+1 dimensions, that events placed at random with fixed density remove the same cell-shape cost that LNO removes (shape cost zero within 1.3% of the regular-lattice value). So LNO is the stand-in for the random substrate, not an extra rule we have to defend separately.
- A 3+1 random substrate with spinors does not exist yet. It needs 4D random cells, Dirac fermions on them and a spin connection from cell-to-cell frame transport. That is a multi-day build and a different study.
- Raw results (nothing subtracted) are reported beside the LNO results, as in GC127.

## Engine and design

- **Engine.** The exact planar engine of GC127 Stage 2c (`src/exgc127s2c.py`): metric depends on z only (dimension 0, Lz = 64 cells, real space, periodic); the three transverse directions (x, y and Euclidean time t, dimension 3) are Bloch momenta on the **mapped grid** (a = 0.9, Lt = 12), as required for PV-balanced quantities. New: V_R as above, determinant from the eigenvalues of D_on (all flavours share one eigen-decomposition). Euclidean signature, as in every CVM vacuum engine.
- **Design.** GC118 design A at s = 1: physical spinor fermions 0.1, 0.2, 0.3 (weight +1), spinor PV partners 0.4, 0.5, 0.6 (weights −10.80, +11.09, −3.29, from STr M⁰ = STr M² = STr M⁴ = 0), μ = 0.1. Wave number q = 2π/64 = 0.098 ≈ μ. Why s = 1 and not GC127's s = 1/2: at s = 1/2 the light flavour would need Lz ≥ 128 and Lt ≥ 20 (about 20× the cost). The momentum dependence of the balanced kernel is small: from GC118's F′(0)/F(0), the q⁴ correction at this q is about 5e-4 of the stiffness, so q ≈ μ costs little.
- **Families** (profile f = A sin(2π(c + ½)/64), metric exp(f σ) per cell, index order z, x, y, t):

| Family | σ (z, x, y, t) | What it is | Exact EH cost / TT cost at small A | EH amplitude factor at A = 0.6 |
|---|---|---|---|---|
| TT | xy off-diagonal (exp(fσ_xy)) | tensor wave (also = clock vs one transverse direction, by t ↔ y symmetry) | 1 | 1 (exactly quadratic) |
| gauge | shear y → y + s(z) | flat space in other coordinates | 0 | 0 |
| CN | (−1, 0, 0, 1) | clock vs normal link | **0 at all A** | 0 |
| CI | (−⅓, −⅓, −⅓, 1) | clock vs isotropic space | 5/9 | 1.005 (not resolvable; linear only) |
| NI | (1, −⅓, −⅓, −⅓) | normal link vs the rest | −1/3 | **1.0454** |

CN costs zero because the (t, z) block is two-dimensional and its EH action is a total derivative (Gauss–Bonnet). In the static sector that is the statement that the clock rate is a Lagrange multiplier, not a free field. These numbers are computed in Stage 0 (`src/exgc129_stage0.py`, `results/EX-GC129/EX-GC129_stage0.json`; the shear's Ricci scalar comes out exactly 0).

**Static linear solve (clock slowing, γ, one G).** CN, CI and NI span the static number = volume subspace (NI = CI − ⁴⁄₃ CN, which also fixes the cross term). With costs κ_X = ΔW_X/ΔW_TT at A = 0.05, a static dust source J > 0 on h_tt gives the response (h_tt, h_nn, h_pp). Define:

- r_G = −h_tt · (TT stiffness)/J, the clock's G over the waves' G;
- γ = −h_pp/h_tt, the transverse-link exponent (GC127's definition).

EH gives (h_tt, h_nn, h_pp) = (−1, −1, +1)·J, so r_G = 1 and γ = 1 (Stage 0: 1.0004 and 0.9995 at A = 0.05). For static dust, attraction and clock slowing are one condition: a test mass's energy M√g_tt falls where clocks slow, so r_G > 0 means attraction. The isotropic-cell alternative (GC127's raw result) would give γ = 1/3.

## Gates (development, before production)

| | Pass if |
|---|---|
| G1a | constant metric: planar spinor engine = uniform formula, ≤ 1e-12 relative |
| G1b | D_on anti-Hermitian part removed, residual ≤ 1e-13 at A = 0.6 (gauge and NI) |
| G1c | linear limit: second difference at ε = 2e-3 (L = 8, uniform grid a = 0, m = 0.5, one flavour) equals the linear engine `exgc116.resp` with GC126's vertex, for TT and CN, ≤ 1e-4 relative |
| G0 | after the A = 0.05 TT job: TT LNO stiffness within 3% of the linear engine's mapped-grid value for design A at the same q (L 20; reference computed in development and written to the pre-run note before production) |
| S1 | grid: TT and CN at A = 0.05 with Lt = 10 vs 12: TT changes ≤ 2%, κ_CN changes ≤ 0.01 |

If G0 fails, production stops and the study is reported as unresolved (the Stage 2b lesson).

## Forecasts (frozen)

| | Pass if | Confidence |
|---|---|---|
| P1 | **clocks slow / attraction:** r_G > 0 | high |
| P2 | **light bending:** \|γ − 1\| ≤ 0.03 | moderate (GC127 got 1.007 at s = 1/2; GC118's covariance errors at s = 1 are ~2%) |
| P3 | **one G:** \|r_G − 1\| ≤ 0.03 | moderate |
| P4 | **clock is a constraint (linear):** \|κ_CN\| ≤ 0.03 | moderate |
| N1 | **coordinate freedom:** \|R(0.05)\| ≤ 0.05 and \|R(0.6) − R(0.05)\| ≤ 0.02, R = ΔW_gauge/ΔW_TT | moderate (GC118's gauge identity was 4.6% at L 16) |
| N2 | **waves keep GR's form:** \|ΔW_TT(0.6)/(144 ΔW_TT(0.05)) − 1\| ≤ 0.02 | moderate–high (Hodge vacuum: 1.2% at A 0.5) |
| N3 | **clock is a constraint (nonlinear):** \|ΔW_CN(0.6)/ΔW_TT(0.6)\| ≤ 0.03 | moderate |
| N4 | **static nonlinear growth:** ΔW_NI(0.6)/(144 ΔW_NI(0.05)) within 1.0454 ± 0.02 (pure quadratic, 1.000, fails) | low–moderate |

All ΔW are LNO costs per site, weighted sum over the six flavours. **Reported, not scored:** raw costs and raw γ, r_G (the uniform lattice term dominates raw at this q by about (m_g/q)² ≈ 9, so raw γ near 1/3 is expected); per-flavour costs; ΔW_NI and ΔW_CI against their EH ratios −1/3 and 5/9.

## Reading the outcomes

- **All pass.** One ghost-free counted vacuum, defined nonlinearly, gives clock slowing and attraction with γ = 1 and one G, coordinate freedom at large amplitude, GR's wave cost, and GR's static nonlinear structure (the clock as a constraint, the e^{−f} growth). That is the unification asked for, at planar symmetry and one scale.
- **P-series pass, N1 fails.** The site-form spin connection breaks local frame rotations at large amplitude; next is the link-transporter form.
- **N4 fails with N1–N3 passing.** Lattice nonlinear errors of order 2% hide the 4.5% EH growth; it would need s = 1/2 or larger A, not a new construction.
- **P2/P3 fail by a few per cent.** Expected size of s = 1 lattice errors (GC118); the s-trend (GC124) would be the next check.

## Cost and run plan

Measured in development on this container (Lz 64, one Bloch point, one core): building S = M^{1/2} plus one eigen-decomposition for all six flavours takes about 1.75 s, so one configuration at Lt = 12 (868 conjugate-paired Bloch points) is about **0.42 core-h**.

| Jobs | Count | core-h |
|---|---|---|
| A = 0.05: TT, gauge, CN, CI, NI | 5 | 2.1 |
| A = 0.6: TT, gauge, CN, NI | 4 | 1.7 |
| flat reference | 1 | 0.4 |
| S1 grid (Lt 10): TT, CN | 2 | 0.5 |
| uniform-cell (LNO) jobs, gates, G0 reference | — | ~0.6 |
| **Total** | | **~5.3** |

Requested cap **6 core-h**, cloud, 4 workers, in-run stop 5.6. Phase 1 = A = 0.05 TT (then G0); phase 2 = everything else. Driver, scorer and a separate recompute (different elimination route for the static solve, independent re-summation of the records) committed before production.

## What this study does not do

- **No counted-matter source.** The source is external dust on h_tt. A body built from the same fermions (a mass-defect slab, as in GC91/92) pulling another through this vacuum is the natural next study.
- **No random substrate in 3+1D** (see above).
- **Planar symmetry, one scale (s = 1), Euclidean.** On-axis wave speed is exactly 1 by the t ↔ z lattice symmetry, so speed is not tested here (GC116/124 measured 0.98–1.00 off axis, linear).
- **Where the frame comes from.** The vierbein is computed from the cell metric in symmetric gauge. A substrate that carries frame data itself (GC116's reading) is not modelled.

## Drift check

This is consolidation more than a new mechanism step: it checks that the pieces found separately (ghost-free spinor vacuum, number = volume, LNO, coordinate freedom, GR's static and wave structure) belong to **one** construction and survive at nonlinear strength. If it passes, the open mechanism questions are narrowed to two: the random substrate in 3+1D (which replaces LNO) and the origin of the frame data.

## Records and protocol

Exploratory track. Plan committed before any production run; `explore/LOG.md` entry with this commit. Records `results/EX-GC129/records/`, scores `EX-GC129_results.json`, recompute `EX-GC129_recompute.json`, note `EX-GC129_note.md`. Platform in every record. GC128's closure is still pending and is not affected by this plan.

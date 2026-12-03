# EX-GC90 plan — a fermion whose square is the lattice Laplacian: the counted Dirac–Kähler field

2026-12-03 | EXPLORATORY | Claude | Planned 2026-12-03 13:30 UTC at the PI's request ("close 87-89 and write the plan"). **PI go-ahead 2026-12-03 13:38 UTC ("run it"), after Revision 1.** Follows the Codex 89 review's recommended next step. Our construction; not LaViolette's Model G and not Chain Theory.

## Why

89 showed that Wilson regulators with identical flat physics and the same vacuum subtraction give opposite signs of the induced stiffness, depending on how the regulator couples to curvature. The proposed escape, "the regulator is the square of the Dirac hop", is false for the Wilson fermion: the squared centred hop has symbol Σ sin²p_i, the Wilson Laplacian 2Σ(1 − cos p_i) (Codex 89). Codex asked for a discrete operator that *is* the square root of a doubler-free Laplacian. Its inner product, links and on-site terms must be specified, and its curved form derived **before** looking at K.

The lattice **Dirac–Kähler (DK)** field does this. It lives on all the cells of the cubic lattice (sites, links, plaquettes, cubes; 8 components per unit cell). Its first-order operator d + d† is built from the coboundary d, which is pure incidence and needs no metric. Its square is exactly the lattice Hodge Laplacian, whose flat symbol is 4Σ sin²(p_i/2) = 2Σ(1 − cos p_i), zero only at p = 0. There is no separate regulator and so no regulator coupling to choose. The metric enters only through the inner product (the Hodge weights), which the counting rule fixes.

## The counted DK Hamiltonian (frozen here, before any calculation)

**Cells.** A cell c has type τ ∈ {0, 1}³ (1 = extended along that axis) and degree k = |τ|. The coboundary d_i raises τ_i from 0 to 1. Its incidence is ±1 with the standard orientation sign (−1)^{#{j < i : τ_j = 1}}, so that d = Σ_i d_i satisfies d² = 0.

**Counting geometry (37B).** A region of rate N has proper spacing 1/N and lapse N. The Hodge weight of a k-cell is (proper volume of its dual cell)/(proper volume of the cell) = N_c^{2k−3}.

**Cell rate (the one rule beyond 37B).** N_c = the geometric mean of N over the cell's vertices. For a link this gives N_c² = N_xN_y, the 37B two-site coincidence. So it is the counting rule's product extended to larger cells.

**Half-density field.** χ_c = (Hodge weight)^{1/2} × the form's value, normalised in the flat inner product, as in 89 §1a.

**Hamiltonian.** H = √V (d̃ + d̃ᵀ) √V + m V Γ, where:
- d̃ = w^{1/2} d w^{−1/2}, with w the Hodge weights;
- V_c = N_c is the lapse on each cell;
- Γ = (−1)^k is the degree parity, which anticommutes with d and d†.

Entry by entry, the coupling from a k-cell c to a (k+1)-cell c′ is **N_{c′}^k N_c^{2−k} × incidence**, and the mass on c is **m N_c (−1)^k**. At uniform N every coupling is N² × incidence, so

  ω(p; N) = N √(N² · 4Σ sin²(p_i/2) + m²),

4 negative and 4 positive states at each p: the same structure as 87's counted dispersion, with the DK lattice symbol.

**Content.** Eight components per unit cell and four filled bands per momentum. The field describes **two four-component Dirac flavours** with no doublers (Becher–Joos). Per-flavour stiffness is K_DK/2.

**Vacuum and LNO.** As 87: the filled sea, minus Σ_x ε_DK(N_x), with ε_DK(N) = −(4/V)Σ_p ω(p; N) per unit cell. The analytic second derivative at N = 1 is used.

**What is derived and what is chosen.**
- **Derived:** d (topology); the Hodge weights (counting); the half-density normalisation and the symmetric lapse (Hermiticity and 89 §1a).
- **Chosen:** the cell rate N_c (geometric mean). The arithmetic mean is run as a reading to measure this one remaining ambiguity.
- **Known limit, stated now:** in curved space a DK field is not two ordinary Dirac fermions. Its flavour index also feels the spin connection (Banks–Dothan–Horn). So this tests a counted fermion species that is natural for a cell substrate. It is not a test of the Wilson–Dirac field of 87–89.

## Readouts

- Axial modulation N = 1 + ε cos(kx), with 8L × 8L transverse blocks.
- Route 1: finite amplitudes ε = 0.01, 0.02 with Richardson.
- Π_DK,ren(j) at L = 24 and 32, j = 1–4. Full axial scan j = 1..16 at L = 32 for m = 0.2 and 0.5. Masses m = 0, 0.2, 0.5 (m = 0 as a reading).
- K_DK by 87's three estimators at L = 24 and 32. The interval rule uses the same-mass comparator error (Codex 88).
- K_tot = 3K_s + K_DK/2 (three scalars plus one Dirac flavour, comparable with 87–89), and K_tot,2 = 3K_s + K_DK (the whole DK field), with K_s frozen (87).
- **Total** axial response 3Π_s(j) + Π_DK(j)/2 for every j at L = 32, using the exact massless scalar sum (87's `scalar_axis`), because Codex noted that 89's minima were fermion-only.
- Reading: the arithmetic-mean cell rate, K_DK at m = 0.2 and 0.5 (L = 24, 32, j = 1–4).

## Checks and predictions

| | Quantity | Prediction | Role |
|---|---|---|---|
| E1 | flat and uniform-N (1.1) spectrum vs ω(p; N) | 1e-12 | dispersion and counting weights |
| E2 | d² = 0 (with transverse phases); (d + d†)² = flat Hodge Laplacian; H Hermitian; Γ anticommutes with d + d† | 1e-13 | operator structure; the "square" property Codex asked for |
| E3 | at m = 0, on a smooth 3D profile (L = 6), H annihilates the constant 0-form: χ₀ ∝ N^{−2}, other degrees zero | 1e-12 | curved form built as derived (the harmonic 0-form survives) |
| E4 | operator action on smooth test forms: lattice H vs continuum √V(d̃ + d̃ᵀ)√V, refinement h = 1/8, 1/16, 1/32 of a fixed axial profile | order 2 ± 0.3 | correct continuum limit of the curved operator |
| E5 | block route vs a full 3D cell-list build, L = 6, j = 1, m = 0.2 and 0.5 | 1e-7 in Π_ren | independent construction |
| E6 | route 1 vs route 2 (exact second-order perturbation in the flat band basis, exact monomial vertices M′ = Σe_vc_v, M″ = (Σe_vc_v)² − Σe_vc_v²), L = 16, j = 1–4, m = 0.2 and 0.5 | 1e-7 absolute | numerical comparator |
| E7 | LNO remnant a/\|ε_DK″\|, L = 32 | ≤ 1e-4 | locality |
| E8 | K_DK change L = 24 → 32 | < 2% | local stiffness |
| **E9** | **sign of K_tot = 3K_s + K_DK/2, m = 0.2 and 0.5** | **not predicted (reported)** | **the physical question** |

**No sign forecast.** I have no reliable analytic estimate for the DK curvature response before computing it. The 89 projector shortcut does not carry over, because the DK couplings depend on cell rates of every degree. Stating a forecast I cannot derive would be decoration.

## Frozen interpretation

- **K_tot interval > 0 for both masses:** a fermion whose square is the lattice Laplacian, with every curved term fixed by counting plus one cell-rate rule, stiffens N with the attractive sign. Report G = 1/(4πK_tot) per flavour and per DK field. If the arithmetic-mean reading has the same sign, the cell-rate choice does not decide it. The next step is then the weak two-body force with this construction's G fixed in advance.
- **K_tot interval < 0:** uniform N is unstable for this construction too (no force implied). The counted-vacuum route to G then fails for the most constrained fermion we can build, unless the cell-rate rule changes. If the arithmetic-mean reading flips the sign, record that the ambiguity has moved from the regulator to the cell rate.
- **Spans zero:** unresolved.
- **Any of E1–E7 fails:** nothing is interpreted until fixed (deviation recorded).

## Budget

8L × 8L blocks (256 at L = 32), about 8× 89's per-mode cost. Estimated 0.3–0.5 core-h in the cloud. **Cap 2 core-h**, with an in-run stop at 1.8 core-h of CPU (lesson from 84).

## Limits

Free field, one loop, static N, LNO assumed. One cell-rate rule plus one reading. The DK flavour index couples to curvature, unlike ordinary Dirac flavours. No force is measured. G is in lattice units.

---

## Revision 1 (2026-12-03, after `review/EX-GC90_plan_codex_review.md`; before any run)

Codex recommended proceeding after revising the physical endpoint and freezing the curved conventions. The operator, the cell rates and the masses are unchanged. This revision supersedes the parts of the original that it changes.

**R1. What is assumed (narrows "derived").**
- **Lapse ordering.** The symmetric sandwich √V D √V is an **assumption**, not forced by Hermiticity. (VD + DV)/2 is also Hermitian with the same uniform spectrum. Its multiplier on an incidence differs by ½(√V_c − √V_{c′})², which is quadratic in the rate variation, so it can change K. It is run as a reading (R5).
- **Finite-cell Hodge rate.** Evaluating both volumes in the Hodge weight at one vertex-averaged rate is a finite-cell prescription.
- **What the reading tests.** Geometric vs arithmetic tests these two averages only.
- **Couplings.** The vertex-to-edge coupling N_vertex² follows from the weights and the lapse rule. It is not derived from 87's two-site hop.

**R2. Which identity E2 tests.** Write D = d̃ + d̃ᵀ for the spatial Hodge operator and T = √V D √V for the massless Hamiltonian.
- **Flat:** (d + dᵀ)² = Σ_i|e^{ip_i} − 1|² × identity (exact).
- **Curved:** D² = d̃d̃ᵀ + d̃ᵀd̃ (the weighted Hodge Laplacian) preserves degree, and d̃² = 0.
- **No claim** is made for T², which carries extra lapse dependence.

**R3. Primary endpoint (replaces E9 and the frozen interpretation's first two bullets).**
- **Primary mixture:** K_full = 3K_s + K_DK, the actual eight-component field. **Secondary, labelled "87 comparison":** K_half = 3K_s + K_DK/2. Halving uses the flat degeneracy and does not define a curved one-flavour theory (Banks–Dothan–Horn).
- **Reported at each mass:** the sign of K_DK itself, both mixture intervals, and both total axial response curves 3Π_s(j) + Π_DK(j) and 3Π_s(j) + Π_DK(j)/2 for j = 1..16 at L = 32.
- **G:** quoted only for a positive, resolved K_full, with its matter content named. If K_half is positive but K_full is not (possible when −6K_s < K_DK < −3K_s), that is **not** attraction for the tested field.
- **Outcomes:**
  - K_full interval > 0 at both masses: conditional attraction for this cell field. The next step is a weak source–probe force with this G fixed in advance.
  - K_full < 0: the uniform reference is unstable in this static functional (no new state or force implied).
  - Spans zero: unresolved.
  - **Mixed masses** (one mass positive, the other not): mass-dependent, both are reported, no G.
  - Full and half disagree, or the sign changes with the cell average or the lapse ordering: **that discrepancy is the result**. It names what must be fixed before a force can be predicted.

**R4. Vacuum subtraction (made explicit).** One uniform sea-energy density per **vertex**, at the vertex rate: E_ren = E_sea − Σ_x ε_DK(N_x), with ε_DK the full eight-component uniform energy per unit cell. This is a **choice**: the vertex anchors the unit cell, and it matches 85–89. The same subtraction is used for the primary rule and for every reading. E7 measures the fitted intercept; a small intercept does not make this choice unique.

**R5. Readings (same subtraction):**
- **(a) Cell average:** arithmetic-mean cell rates.
- **(b) Lapse ordering:** (VD + DV)/2 with geometric means.

Each gets K_DK, K_full and K_half at m = 0.2 and 0.5 (L = 24, 32, j = 1–4).

**R6. Continuum check E4 (specified).**
- **Domain and profile:** periodic, physical length 8 in x. Fixed profile N = 1 + 0.2 cos(2πx/8). Transverse dependence e^{iqy} with q = 0.7 physical. Spacing h = 1/8, 1/16, 1/32.
- **Test forms:** a smooth test form with nonzero components in **every** degree (0–3).
- **De Rham map:** the cochain value on each oriented cell is the **exact integral** of the continuum form over that cell. Integration is analytic in y (the e^{iqy} factor) and by 8-point Gauss–Legendre in x. So d needs no powers of h (Stokes).
- **Hodge weights:** these carry the h dependence, w_c = (h/N_c)^{3−2k}.
- **Error measure:** lattice T(cochain of χ) vs the cochain of the continuum T applied to χ. Each cell's difference is divided by the cell's coordinate measure h^k, and the error is the max norm.
- **Raising and lowering** (the d̃ and d̃ᵀ parts) are tested separately.
- **Prediction:** order 2 ± 0.3 for each part. A first-order result would mean a centring or weighting error, not an accepted outcome.

**R7. Massless control (diagnostic, separate from the massive decision).** On the L = 6 box with a nonuniform 3D profile, T at m = 0 must have nullity exactly **8** (Betti numbers 1, 3, 3, 1 of the 3-torus). Zero is counted as |λ| < 1e-10 · max|λ|, and the gap to the first nonzero |λ| is reported. In sea energies, eigenvalues within this threshold contribute zero. m = 0 stiffness stays a reading.

**R8. Comparators and the interval rule.**
- **E6 (exact route 2):** shared-vertex exponents are combined before forming the monomial derivatives. It is applied to the geometric rule (primary) and the geometric lapse-ordering reading only; the arithmetic reading is checked by E5.
- **E5:** as before (block vs full 3D, axial j = 1, L = 6), **plus E5b**, a face-diagonal mode N = 1 + ε cos(2π(x + y)/6). That mode is checked by full 3D finite amplitude vs full 3D exact perturbation in the plane-wave basis, to 1e-7. Its Π_ren is reported against the axial Π at the nearest k̂² as an angular reading.
- **Intervals:** both mixtures are widened by the same-mass maximum of the E5 and E6 errors, divided by k̂² of the lowest mode.
- **If E8 exceeds 2%, or E7 exceeds 1e-4:** run L = 40, j = 1–4, and a fit-window check (j = 1–3 vs 2–4) before calling it an implementation failure. Report both.

**Budget:** unchanged estimate plus the readings (about +0.2 core-h). Cap 2 core-h, in-run stop at 1.8.

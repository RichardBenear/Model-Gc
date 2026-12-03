# EX-GC90 plan — a fermion whose square is the lattice Laplacian: the counted Dirac–Kähler field

2026-12-03 | EXPLORATORY | Claude | Planned 2026-12-03 13:30 UTC at the PI's request ("close 87-89 and write the plan"). **Not run; needs the PI's go-ahead.** Follows the Codex 89 review's recommended next step. Our construction; not LaViolette's Model G and not Chain Theory.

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

# EX-GC100 plan — must a contact span a d-simplex? (2D bound bodies)

2026-12-04 | EXPLORATORY | Claude | Planned at the PI's request ("close 99 and plan the next test", 03:00 UTC). **PI go-ahead 2026-12-04 03:03 UTC ("go ahead"), cap 1 core-h.** Our construction; not LaViolette's Model G and not Chain Theory. **PI CLOSED 2026-12-04 03:18 UTC (Richard: "close 100. Plan the next").**

## Why

GC99's single counting rule U weighs a term as N^(1 + ℓ + d(p−1)). For a four-fermion contact (ℓ = 0, p = 2) that is N^(1+d). Under site counting a contact spread over s sites weighs N^s, so U says a contact respects universal free fall only if it spans s = d + 1 sites: a d-simplex. GC97 checked this in 1D, where d + 1 = 2. One dimension cannot tell "a simplex" from "always two sites". This study goes to 2D, where the simplex is a triangle (s = 3), and measures how bodies bound by contacts of s = 1, 2, 3 and 4 sites fall.

## Forecast on paper (Stage A)

Bodies are stationary solitary waves of a counted Dirac field with an attractive scalar contact (2D lattice Soler / Gross–Neveu). At fixed charge, Derrick scaling in d dimensions gives E_hop + d·E_int = 0. The active lapse charge is Q_a = Σ ∂H/∂N = 2E_hop + E_mass + s·E_int. So

**Q_a/E = 1 − (d + 1 − s)·E_int/E**, which in 2D is 1 − (3 − s)·E_int/E.

- s = 3 (triangle) and the covariant weight C give Q_a = E: universal fall.
- s = 1, 2, 4 fall at 1 + 2|E_int|/E, 1 + |E_int|/E and 1 − |E_int|/E (E_int < 0): faster, faster and slower than universal.
- If passive = active (action principle) and inertia = E (lattice Lorentz invariance in the limit), the Eötvös parameter between two bodies is **η = −(3 − s)·Δ(E_int/E)**, which is zero only at s = 3.

The alternative "a contact is always a two-site event" (true in 1D) predicts that s = 2 is universal in 2D. The test separates the two.

## Stage B — numerics (2 + 1 D)

**Model (flat lattice, all couplings identical at N = 1).**
- Kogut–Susskind staggered fermion on a square lattice, spacing h. One complex component per site; a 2 × 2 cell (size a = 2h) carries two tastes of a two-component Dirac fermion.
- H = Σ hop + Σ m ε_x |χ_x|² + Σ_cells V_c, with hop phases η₁ = 1, η₂ = (−1)^{x₁}, ε_x = (−1)^{x₁+x₂}, m = 1.
- Contact per cell: V_c = −(G/2a²)·S_c², with S_c = Σ_{x∈c} ε_x|χ_x|² the cell's scalar density (Lorentz scalar, as GC97). G = 1 unless development shows a better value (fixed before production).

**Lapse weights.** Hop N_xN_y, mass N_x (derived in GC97 and GC99). The contact V_c gets one of:
- **C:** covariant, (cell-mean N)³;
- **s = 1:** N at the cell's (0,0) site;
- **s = 2:** N_(0,0)N_(1,0);
- **s = 3:** N_(0,0)N_(1,0)N_(0,1), a triangle (2-simplex);
- **s = 4:** all four sites;
- **R1-mono (reading, not scored):** R1 per monomial of S_c² (on-site |χ|⁴ one-site, cross terms two-site). Forecast Q_a/E = 1 − (2E_os + E_cross)/E, both from flat energies.

For a uniform gradient the force depends only on Σ ∂H/∂N, so which s sites carry the weight does not matter.

**Bodies.** Stationary χ = e^{−iωt}φ at ω = 0.9, 0.75 and 0.6, found by sparse Newton on the lattice equations. The starting guess is the continuum 2D Soler profile ψ = (v(r), i u(r) e^{iθ}), solved as a radial ODE and placed in one taste. If Newton fails from that guess, continue in ω from 0.95. Box half-width 16; spacings h = 0.2, 0.14 and 0.1.

**Measurements (as GC96 and GC97, t = 0):** E and its pieces; Q_a with a finite-difference check; Q_p from N = 1 + g x at g = ±1e-4 through the RK4 momentum rate (same-sublattice central difference); M_i from a Lorentz boost of the stationary state (spinor boost plus phase, 2D cubic-spline interpolation per sublattice, u = 0.05 and 0.1, u² Richardson). Limits h → 0 by h² Richardson from h = 0.14 and 0.1, as GC97 found the lattice momentum error is h².

**Stage B0 (go/no-go, inside the cap).** Production needs lattice solitary waves with residual ≤ 1e-9 at every (ω, h) and the lattice Derrick identity |E_hop + 2E_int|/E falling with h. If they are not found within 0.3 core-h of development, stop and report; nothing is scored.

**Scored predictions:**

| | Prediction | Role |
|---|---|---|
| B1 | checks: Newton residual ≤ 1e-9; Q_a FD ≤ 1e-8 relative; Q_p linear in g ≤ 1e-6; δt-stable ≤ 1e-5; Derrick \|E_hop + 2E_int\|/E decreasing with h and ≤ 1e-3 in the h → 0 limit | sound |
| B2 | passive = active: \|1 − Q_p/Q_a\| ≤ 1e-3 in the h → 0 limit, every body and weighting | action principle |
| B3 | C and s = 3: \|Q_p/M_i − 1\| ≤ 2e-3 in the limit, every body | the triangle falls universally |
| B4 | s = 1, 2, 4: Q_p/M_i − 1 within 3% (relative) of −(3 − s)E_int/E in the limit, every body; \|E_int/E\| ≥ 0.05 at ω = 0.6 | counting predicts the violation's size |
| B5 | the Eötvös parameter η(0.9 vs 0.6), fitted linearly in s over s = 1–4, crosses zero at s = 3.00 ± 0.05, and \|η(s = 2)\| ≥ 10 × max(\|η(C)\|, \|η(s = 3)\|) | simplex, not "always two sites" |

Tolerances follow GC97's experience: the h → 0 limits are scored, not a single spacing, because the lattice momentum's error is h² and was what failed GC97's B2.

## Frozen interpretation

- **B1–B5 pass.** The contact rule scales with dimension as U says: a contact must span a d-simplex (2 sites in 1D, a triangle in 2D, a tetrahedron in 3D). "Always two sites" is ruled out. Together with GC97–GC99 this makes U the counting rule for everything we have tested: hops, masses, gauge fields, light and contacts. Next: the gauge-bound body (binding energy held in a counted gauge field, no chosen weights), starting with the 1D Schwinger-type meson.
- **B3 fails for C as well as s = 3.** The 2D lattice estimators are not sound (boost, momentum or Derrick); fix before reading.
- **B3 passes for C but not s = 3, or s = 2 is universal.** U's contact rule is wrong in 2D; return to the rule.
- **B0 fails.** No reading; report the solver problem and propose either a different 2D fermion (Wilson) or a radial reduction.

## Budget

- Development and B0: up to 0.3 core-h.
- Production: 3 ω × 3 h bodies; each body has one Newton solve (up to about 2 × 10⁵ real unknowns at h = 0.1), 2 boosts, and 6 weightings × 3 momentum-rate pairs. Estimated 0.3–0.5 core-h, measured in development before production.
- **Cap 1 core-h**, with an in-run stop at 0.9.

## Limits

- 2D only; the 3D tetrahedron is derived, not simulated.
- Classical fields, t = 0 measurements, static N; two tastes are present in the lattice but the body is placed in one.
- Mostly a check that lattice bodies obey 2D Derrick scaling with the counted weights; the forecast follows from the weight exponents once that holds. The new content is the dimension dependence (s = d + 1).
- It does not test why matter sources N, nor dynamics.

## Implementation notes (before production, 2026-12-04)

- Code: `src/exgc100.py`. Box: sites at ((i − K)h, (j − K)h), n = 2K per side with K = 2·round(L/2h), L = 16; the origin is an even (ε = +1) cell-corner site. Cells are the 2 × 2 blocks with even corner (2I, 2J); corners ordered (0,0), (1,0), (0,1), (1,1), so s = 3 is the triangle (0,0), (1,0), (0,1). G = 1 (kept).
- **Solver (B0 passed in development):** the stationary state has φ = u (real) on even sites and iv (real v) on odd sites, which the flat equations preserve; one real unknown per site. Sparse Newton (scipy spsolve) on D φ − (G/a²) S_c ε φ = ωφ. Start at ω = 0.9 from the non-relativistic guess: u = √2 h √(E_b/G) R(√(2mE_b) r) on even sites with R the Townes profile and E_b = m − ω, v = (hop u)/(m + ω) on odd sites. Continue in ω by steps of 0.05 to 0.6, each from the previous solution. (Direct starts converged at 0.9 and 0.75 but not at 0.6.)
- **Measurements:** as GC97. Lattice momentum P = Σ Re[χ*(−i)(χ_{x+2e₁} − χ_{x−2e₁})/(2a)]. Q_p from the ±δt RK4 momentum rate in N = 1 ± g x. Boost: S = exp(θα_x/2), where α_x maps sublattice (p, q) to (1 − p, q) (η₁ = 1), with bicubic splines per sublattice for φ(γx, y) and the phase e^{iωγux}. R1-mono's on-site and cross monomials are the expansion of S_c².
- **FD check:** each site's N moved by ±1e-4 and H differenced piece by piece (development: ≤ 1e-10).
- **h → 0 limits:** h² Richardson from h = 0.14 and 0.1 (scored); h = 0.2 is reported and used by the separate recompute (h² Richardson from 0.2 and 0.1).
- **Development run (h = 0.2 and 0.1, discarded and re-run in production):**
  - all Newton residuals ≤ 1.4e-11; E_int/E = −0.089, −0.192, −0.267 at ω = 0.9, 0.75, 0.6, nearly h-independent;
  - Derrick (E_hop + 2E_int)/E: 8.6e-4, 3.0e-3, 4.4e-3 at h = 0.2 and 2.1e-4, 7.2e-4, 1.1e-3 at h = 0.1 (falls by 4 per halving);
  - 1 − Q_p/Q_a falls by 4 per halving (0.0086 → 0.0021 at ω = 0.9; differs slightly by weighting at ω = 0.6, 0.957–0.977 at h = 0.2);
  - M_i/E 0.993 → 0.998 (ω = 0.9); boosted H/(γE) = 1 within 3e-6; one flat step keeps |χ| to 4e-16;
  - h = 0.1 lattice Q_a/E: C and s = 3 1.0002–1.0011, s = 1 1.179–1.535, s = 2 1.090–1.268, s = 4 0.911–0.734 (forecast 1 − (3 − s)E_int/E).
  - Edge amplitude: 1.3e-3 of peak at ω = 0.9 (L = 16 kept; field energy there ~1e-6 of E).
  - Cost: about 1.5 cpu-min per h = 0.1 body set; development total about 0.05 core-h.

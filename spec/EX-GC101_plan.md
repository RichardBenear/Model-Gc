# EX-GC101 plan — what does the gauge field count? A gauge-bound body (1D quantum meson)

2026-12-04 | EXPLORATORY | Claude | Planned at the PI's request ("close 100. Plan the next", 03:18 UTC). **PI go-ahead 2026-12-04 03:23 UTC ("go ahead"), cap 1 core-h.** Our construction; not LaViolette's Model G and not Chain Theory. **PI CLOSED 2026-12-04 13:24 UTC (Richard: "close gc101 and run 102").**

## Why

GC97–GC100 settled the counting weights for matter (hops, masses, contacts) and for light. One piece is still assumed. GC99's rule U gave the gauge field's electric energy E² the weight N² "in count normalisation". That needs a d-dependent rescale of E, which is trivial only in 3D, and U does not derive it. Light could not tell the difference: a canonical rescale changes no speed (GC98).

A body whose binding energy sits in the gauge field can tell. In 1D the electric field between two opposite charges is fixed by Gauss's law, E = the charge to the left, so the field energy of a meson depends on which weight E² carries. This is also the step GC97 suggested: a body with no hand-chosen weights, bound by a counted gauge field.

## Stage A — a geometric form of the rule (paper, sympy)

**Rule U-geometric (frozen).** Every lattice variable is a count attached to a cell of definite dimension k:
- fermion number, |χ|², counts per site (its dual d-cell);
- electric flux E counts field lines through the (d − 1)-face dual to a link (in lattice gauge theory its eigenvalues are integers);
- magnetic holonomy B counts circulation around a plaquette (a 2-cell).

A term's weight is: lapse N × proper volume of the term's support (h/N)^d × the product of its proper densities (each count divided by the proper measure (h/N)^k of its cell) × one factor N per proper derivative (difference over a proper link length h/N). All N-dependence comes from the lapse and proper sizes; nothing is fitted.

**Forecasts (scored, A1):** U-geometric gives the covariant power for every term, in d = 1, 2, 3, with no rescale:

| term | count, cell | U-geometric power | covariant |
|---|---|---|---|
| fermion mass | χ*χ, d-cell | 1 | 1 |
| fermion hop | χ*χ, d-cell, 1 derivative | 2 | 2 |
| n-fermion contact | (χ*χ)^(n/2), d-cell | 1 + d(n/2 − 1) | same |
| electric energy E² | flux, (d − 1)-face | d − 1 | d − 1 |
| magnetic energy B² | holonomy, 2-cell | 5 − d | 5 − d |

So GC99's "1 + ℓ" entry for E² and B² is the 3D case of this rule, and the d-dependent rescale is not needed when flux is the count.

**A2 (scored):** the two readings differ for a body bound by Gauss-law flux, except in 3D:
- U-geometric (flux is the count): E² weight N^(d − 1), which is N⁰ in 1D;
- U-literal (GC99, E² as one link coincidence): N².

## Stage B — a gauge-bound quantum meson (1 + 1 D Schwinger model, exact diagonalisation)

**Model.** Kogut–Susskind staggered lattice Schwinger model, open boundaries, Gauss's law used to eliminate the link fields, background field zero, g = 1:
H = (1/2a) Σ (χ†_n χ_{n+1} + h.c.) + m Σ (−1)^n χ†_n χ_n + (g²a/2) Σ_l L_l², with L_l = Σ_{n≤l} [χ†_n χ_n − (1 − (−1)^n)/2] the integer flux on link l.
Jordan–Wigner to spins; zero-charge sector; ground state (vacuum) and lowest excitation (the meson) by sparse Lanczos.

**Lapse weights for a uniform N (Hellmann–Feynman).** Hop N², mass N, flux energy N^c with:
- c = 0 (U-geometric = covariant in 1D),
- c = 2 (U-literal),
- c = 1 (a midpoint control).

Pieces are vacuum-subtracted expectation values: T, M_m, W for the hop, mass and flux energy, E = E₁ − E₀.
Active charge: Q_c = 2T + M_m + c·W (meson minus vacuum).

**What the lattice must give.** The 1D lattice Hamiltonian has an exact scaling: H(λ) = λ² T + λ M + W = λ·H(a → a/λ) at a fixed number of sites. So exactly on the lattice, Q₀ = E − a ∂E/∂a at fixed site count. In the continuum and in a box of length L, that is Q₀ = E − L ∂E/∂L: the meson's rest energy plus twice its box (centre-of-mass) kinetic energy. That is the E(1 + v²) of a moving body that GC86 found, so a gauge-bound body at rest and in an infinite box falls universally with c = 0. With c ≠ 0, Q_c = Q₀ + c·W, a violation of size c·W/E.

**Bodies.** Lowest meson at m/g = 0.1, 0.3 and 1.0, which changes the flux share W/E. Box lengths gL = 6, 8 and 10; lattice spacings with 12 to 22 sites (largest Hilbert space C(22, 11) ≈ 7 × 10⁵).

**Measurements.**
1. E, T, M_m, W for vacuum and meson.
2. Q_c for c = 0, 1, 2.
3. E − L ∂E/∂L, from neighbouring boxes at the same spacing.
4. The centre-of-mass box term, fitted as E(L) = M_∞ + κ/L², giving the infinite-box rest energy M_∞ and the infinite-box Q_c.

**Scored predictions:**

| | Prediction | Role |
|---|---|---|
| B1 | Lanczos residual ≤ 1e-9; Hellmann–Feynman Q from a ±1e-4 uniform-N finite difference of E agrees with 2T + M_m + cW to ≤ 1e-7 relative; exact-scaling identity Q₀ = E − a∂E/∂a holds to ≤ 1e-6 | sound |
| B2 | c = 0: Q₀ − (E − L ∂E/∂L) → 0 as a → 0, below 1% of E at the finest spacing, each m and L | covariant flux count matches the 1D lattice |
| B3 | c = 0, infinite-box extrapolation: \|Q₀/M_∞ − 1\| ≤ 2% for all three masses | the gauge-bound body falls universally at rest |
| B4 | c = 2: Q₂/E − Q₀/E = 2W/E exactly (identity), with W/E ≥ 0.1 for at least one mass, so η(c = 2) between the lightest and heaviest meson exceeds 10 × η(c = 0) | U-literal would break universality by a forecastable amount |

## Frozen interpretation

- **A1, B2 and B3 pass.** The gauge field's counted variable is the flux, and its energy weight is N^(d − 1). U-geometric then covers every term tested, in every d, with no rescale, and GC99's caveat is removed. A body bound entirely by a counted gauge field falls universally with no weight chosen by hand. Its gravitating charge includes its internal kinetic energy as E(1 + v²), as GC86 found for fields. Next: why matter sources N (the source side), or a 3D gauge-bound body.
- **A1 fails.** U-geometric is not a consistent rule; revert to GC99's U and its stated caveat.
- **B2 fails.** The meson's energy is not converged in a or L at these sizes; enlarge before reading anything.
- **B3 fails while B2 passes.** The infinite-box extrapolation is not settled at these box sizes; report as unresolved.

## Budget

- Stage A: seconds.
- Stage B: about 3 masses × 3 boxes × 4–5 spacings ≈ 40 Lanczos runs, the largest about 7 × 10⁵ states, plus 2 Hellmann–Feynman finite-difference runs per case. Estimated 0.2–0.5 core-h; measured in development first.
- **Cap 1 core-h**, with an in-run stop at 0.9.

## Limits

- 1D, where the gauge field has no propagating light. 2D and 3D gauge-bound bodies are counted on paper only.
- Only active charge versus energy. Passive = active (action principle) and inertia = energy (Lorentz) were tested for matter in GC96, GC97 and GC100, but not here.
- Exact diagonalisation limits sizes to about 22 sites, so the continuum and infinite-box limits are extrapolations.
- The B2 identity is close to exact lattice algebra; the physical content is that the box and lattice terms vanish in the limit, and the size of the U-literal violation.
- The vacuum's own N-dependence is subtracted, not explained (the vacuum counterterm question from GC50 and GC85 remains).

## Implementation notes (before production, 2026-12-04)

- Code: `src/exgc101_stageA.py` (sympy; imports GC99's covariant Maxwell and fermion powers) and `src/exgc101.py` (exact diagonalisation: zero-charge basis of C(Ns, Ns/2) bit strings, sparse T, mass and flux operators, scipy `eigsh` for the two lowest states, tol 1e-13).
- **Stage A ran before this note** (a derivation, seconds): A1 and A2 hold in d = 1, 2, 3.
- **Hop sign:** the phase χ_n → i^n c_n makes the hop real, (1/2a)Σ(c†_n c_{n+1} + h.c.); nearest-neighbour Jordan–Wigner strings are trivial and the overall hop sign is a unitary relabelling.
- **Grid:** Ns = 12, 14, 16, 18, 20, 22 at every L = 6, 8, 10 and m = 0.1, 0.3, 1.0 (a = L/Ns, from 0.83 down to 0.27). Finite-difference checks (Hellmann–Feynman in N, exact scaling identity) only for Ns ≤ 18 to save cost; they test algebra that does not depend on Ns.
- **Estimators:**
  - B2: D = −a ∂E/∂a at fixed L, from a quadratic in a through Ns = 18, 20, 22, evaluated at Ns = 22; also from Ns = 14, 16, 18 at Ns = 18 to show the trend. Since Q₀ = E − a∂E/∂a|_Ns exactly, Q₀ − (E − L∂E/∂L) = D.
  - B3: continuum values at each L from a quadratic fit in a over Ns = 16–22 (E_c and Q₀_c); infinite box from fitting X(L) = X_∞ + κ_X/L² over L = 6, 8, 10 (three points, two parameters; the residual is reported). Score Q₀_∞/M_∞ with M_∞ = E_∞. Reading: κ_Q versus 3κ_E (forecast Q₀ = M + 3κ/L², the E(1 + v²) of a box mode).
  - B4: η(c) = (Q_c/E)_∞(m = 0.1) − (Q_c/E)_∞(m = 1.0), with each ratio from the same continuum and infinite-box pipeline (finite boxes are not used for η, because the box kinetic term differs between mesons).
- **Reading, not scored:** the improved staggered mass m − g²a/8 (Dempsey, Klebanov, Pufu and Søgaard 2022), with the shift carried at the flux-energy weight. In development it converges from the other side, so plain and shifted values bracket the continuum.
- **Development run (discarded):** Hellmann–Feynman agrees with the N finite difference to ≤ 7e-10; scaling identity ≤ 5e-9 relative; eigen residuals ≤ 3e-14. The meson energy still moves by about 0.5% per step at Ns = 22 (for example m = 0.3, L = 6: 1.2731, 1.2679, 1.2636 at Ns = 18, 20, 22). The finest-spacing D/E is about 2–4%.
- **Disclosed risk: B2 is expected to fail its 1% bound** because O(a) staggered artifacts are larger than planned at these sizes. B3's extrapolations carry this uncertainty too. The bounds are not changed.
- W/E at Ns = 16, L = 6: 0.34, 0.26, 0.13 for m = 0.1, 0.3, 1.0.
- Cost: Ns = 22 is about 35 s per eigenproblem; the grid is about 0.25 core-h with the reading.

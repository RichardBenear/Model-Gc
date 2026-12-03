# EX-GC86 plan — a stated vacuum rule for the firing rate, and the field it gives around a source

2026-12-03 | EXPLORATORY | Claude | PI go-ahead 2026-12-03 01:46 UTC ("go ahead with the 86 plan and run it"). Frozen before any run. Codex 85 review, next steps 1 and 2. Our construction; not LaViolette's Model G and not Chain Theory.

## The rule (stated before computing)

**Local normal ordering (LNO).** The substrate counts a site's zero-point energy relative to the vacuum of a uniform substrate firing at that site's own rate. For the counted scalar of 85 (kinetic N⁻⁴, gradient 1, mass N⁻²):

  E_ren[N] = E_vac[N] − Σ_x ε(N_x),  ε(N) = (1/V) · ½ Σ_p √(N⁴ λ_p + m² N²),

with λ_p = Σ_i 4 sin²(p_i/2) the flat lattice eigenvalues. ε(N) is computed from the uniform problem alone; it is the same function for every profile and every source. For m = 0, ε(N) = e N² exactly.

Physical reading: energy is measured against the local ground state of the substrate, as a clock in a region of rate N would measure it. Excitations (real particles) are not subtracted.

**What is by construction (said plainly).** LNO removes the uniform tadpole and mass term exactly, because it is defined from the uniform problem. That part is not a test. What is tested: whether anything else is left (a long-wavelength remnant would mean the rule is not local), whether the remaining energy is non-negative, whether real excitations still source N with GR's weight, and whether the field around a localised source is Newtonian.

## Tests

- **T1 locality.** Π_ren(k) = Π(k) − ε″(1) on axial modes j = 1–4 at L = 16, 24, 32, m = 0 and 0.5 (85's block diagonalisation). Fit Π_ren = a + K k̂² + c k̂⁴ through j = 1–3.
- **T2 positivity.** E_ren for 20 random smooth profiles (δN = sum of 6 random Fourier modes with |k| ≤ 2·2π/L, rms 0.02–0.2), massless and m = 0.5, full 3D diagonalisation at L = 8.
- **T3 excitations still source N.** For each flat mode p, the Hellmann–Feynman lapse charge q_p = Σ_x ∂ω_p/∂N_x at N = 1, from the lattice eigenproblem by finite differences of uniform N, against 2 − m²/ω_p² times ω_p (continuum T⁰⁰ + Tⁱⁱ of one quantum = E(1 + v²)).
- **T4 field around a source.** Massless, L = 32 periodic, full 3D kernel Π_ren(k) for every lattice k from the exact second-order sum Π(k) − 2e = (1/V) Σ_p [w(p+k) − w(p)]² / [w(p+k) + w(p)] (Codex 85; validated in C2). Source q(x): Gaussian, σ = 1.5, total Q = 1, with a compensating uniform background (k = 0 excluded) and mean δN fixed at 0. Static response δN_k = −q_k / Π_ren(k). Reference: δN_ref,k = −q_k / (K₀ k̂²) with K₀ = 0.028556 (85's L = 32 value, frozen here), i.e. the periodic lattice Green function for 1 − N = Q/(4πK₀ r). Readout along the x axis and the face diagonal at r = 3–12.
- **T5 without the rule.** Same source with the unsubtracted kernel Π(k) = Π_ren(k) + 2e.

## Predictions (written before any run)

| | Quantity | Prediction | Basis |
|---|---|---|---|
| P1 | remnant a/Π(0) (T1), both masses, L = 32 | \|·\| ≤ 1e-5 | LNO is local: the long-wavelength cos response joins the uniform one |
| P2 | K from T1 vs 85 (m = 0 L = 32: 0.028556) | equal to 1e-6 relative (massless) | ε″ for m = 0 is exactly 2e |
| P3 | min E_ren over T2 profiles | ≥ −1e-10 (massless: Codex's bound); m = 0.5 reported | — |
| P4 | q_p / ω_p vs 2 − m²/ω_p² (T3) | to 1e-6 for all p, m = 0 and 0.5 | uniform N scales the lattice eigenproblem exactly |
| P5 | δN / δN_ref at r = 6–10, axis and diagonal (T4) | within 0.95–1.05 | K is the long-wavelength stiffness; k⁴ terms matter only near the source |
| P6 | \|δN_unsub / δN_sub\| at r = 8 (T5) | < 0.01 | the mass term 2e ≫ K k̂² at these k |

**Decision rule.** If P1, P4, P5 and P6 hold (P2, P3 as checks): the record says that one stated rule, local normal ordering, turns the counted vacuum into a Newtonian firing-rate field (1 − N = Q/(4πK r) outside a source, G = 1/(4πK) in lattice units), keeps real excitations as sources with weight T⁰⁰ + Tⁱⁱ, and needs no other tuning for this species. It does not derive why the substrate uses LNO, and it is one boson species, static. If P1 fails, LNO is not a local rule and the vacuum problem is not solved this way. If P5 fails, the stiffness does not give a clean 1/r at these distances.

## Checks

- C1. Π(k) from the exact sum vs 85's block diagonalisation on axial modes j = 1–4, L = 32: 1e-6 relative.
- C2. The sum vs full 3D diagonalisation at L = 8 for one off-axis k (1, 1, 0): 1e-6 relative.
- C3. Response check: applying Π_ren(k) to δN returns −q to 1e-12.
- C4. Separate recomputation of P5 by a real-space route: solve K₀ ∇²_lattice δN_ref = q with conjugate gradients (independent of the FFT reference), 1e-8.

## Budget

Seconds to minutes in the cloud (the T4 kernel sum is V² ≈ 1e9 multiply-adds). Cap: the 2 core-h exploratory default.

## Limits

Static N, one loop, one boson species, lattice units. LNO is chosen, not derived. Fermions and time dependence are next.

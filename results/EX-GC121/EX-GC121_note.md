# EX-GC121 note — does "number = volume" remove the Λ tuning? (paper check)

2026-12-06 | EXPLORATORY, paper check | Claude | PI CLOSED 2026-12-06 00:42 UTC ("close 121") | PI request 00:27 UTC ("Go ahead with the paper check for lambda"), plan go-ahead 00:34 UTC ("yes"). Development compute only (about 0.02 core-h, `src/exgc121_check.py`). CVM, our construction.

## Result first

- **Yes for Λ, but GC119's leftover term was not Λ.** The CVM vacuum's covariant vacuum energy (Λ) sits entirely in the volume (trace) direction. "One cell = one fixed unit of proper 4-volume" (unimodular) removes it exactly, without tuning.
- **GC119's tensor "uniform term" is a non-covariant lattice graviton mass, not the cosmological term.** The response engine measures uniform responses along g = exp(h), which keeps the volume fixed for traceless h. Along that path a covariant Λ√g contributes nothing to the TT direction at any order. Number = volume does not remove that term, and it does not need to: it is a lattice artefact that shrinks as the PV masses fall relative to the lattice scale (GC113: r0 −1.98/−0.90/−0.34 at μ .2/.1/.05).
- This **corrects the GC119 reading** ("the survivor is the continuum cosmological-type term"); see the addendum there. Imposing STr M⁴ ln M² = 0 cancelled a lattice term with m⁴ ln m² dependence. GC120 found the same kind of lattice term in the entanglement lattice.
- The EX-GC121 check proposed in the thread (TT + ½·tadpole = 0) is already answered by the parametrisation, so no run is needed.

## Evidence

1. **Engine parametrisation.** Exact W(g) for a uniform metric on the same mapped grid (m = 0.1, L = 20):
   - Second derivative along g = exp(εσ_xy): −0.8236730. The stored response is −0.8236730 (agrees to 1e-9 with Richardson extrapolation).
   - Along g = 1 + εσ_xy: −4.8202 = stored − 2t, with tadpole t = ∂W/∂h_xx = 1.998.
   - The diagonal part works the same way (stored xx = linear-path xx + t). At m = 0.5 the same relations hold (t = 1.959).
2. **The Λ pattern.** In the exp parametrisation, a covariant ρ√g = ρ e^{tr h/2} gives uniform invariants a = b = ρ/4 and c = 0 (pure (tr h)²). The balanced designs show this pattern, a ≈ b ≫ |c|:

| Design | b (stored) | ρ = 4b | continuum ρ = −STr m⁴ ln m² /(4π²) per counted flavour | c (TT, non-covariant) |
|---|---|---|---|---|
| GC118 A | 2.28e-4 | 9.1e-4 | 1.11e-3 | −2.8e-5 |
| M6 | 1.04e-4 | 4.1e-4 | 4.5e-4 | −6.7e-6 |
| M4ln | 1.81e-5 | 7.2e-5 | 0 | +7.5e-6 |
| both | 4.6e-6 | 1.8e-5 | 0 | +3.0e-6 |
| tuned | 6.32e-5 | 2.5e-4 | 2.4e-4 | 0 (by construction) |

   The volume-direction term is the continuum vacuum energy to 6–18% wherever that is non-zero, plus a small lattice residual. The thread message of 00:29 UTC called it a non-covariant "volume stiffness". That was wrong: I had read it in the linear parametrisation.
3. **Number = volume.** Fixing √g per cell sets tr h = 0 in the exp parametrisation. The ρ term is then a constant and drops out (unimodular gravity), and Λ re-enters only as an integration constant, set by the global count. Compare CDT's fixed N4, which gives Λ ∝ 1/√V4, and Sorkin's causal-set estimate Λ ~ 1/√N.

## What remains

- **Lattice TT graviton mass.** It needs lighter PV fields (larger L), or acceptance as an O(μ²a²) artefact. It is not a cosmological-constant problem.
- **Counting rule in unimodular coordinates.** The GC37B weak-field counting (bending ×2) used isotropic coordinates, where cell count is not proper volume. Adopting number = volume means re-deriving the counting with each cell a fixed proper 4-volume. Locally, GR's predictions should be unchanged.

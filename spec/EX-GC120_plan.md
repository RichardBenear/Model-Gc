# EX-GC120 plan — is the induced G the vacuum's entanglement per unit area?

2026-12-06 | EXPLORATORY | Claude | Richard: "yes, go ahead with step 1 plan" (2026-12-05 23:58 UTC). This is the plan only; the run needs its own go-ahead. Requested cap **1.5 core-h**, in-run stop at 1.4. CVM, our construction.

## Why

GC108–119 showed that the counted vacuum of PV-regulated spinor fermions induces Einstein gravity with 1/G ∝ STr M² ln M². The literature on spacetime emergence from entanglement (Jacobson 1995, 2016; Susskind–Uglum; Larsen–Wilczek; Kabat) rests on the claim that the vacuum entanglement entropy across any surface is S = A/4G, with the *same* G as the induced one. In the continuum this is known for minimally coupled spinors. Here we test it on the CVM's own vacuum, with G taken from our earlier measurements and no fitting.

If it holds, "G = entanglement per unit area" becomes a measured property of the model. That links the mechanism we have (vacuum stiffness) to the emergence programme. It does not, by itself, explain why local rates exist (see Limits).

## Set-up

- **Flat-space vacuum.** For a flat metric the spinor coupling V_R vanishes, so the vacuum state is that of free massive lattice fermions. The entanglement is that of this ground state across a plane.
- **Hamiltonian lattice.** Entanglement needs a Hilbert space on a time slice. I use the Kogut–Susskind (staggered) Hamiltonian on a 3D cubic lattice: hop (i/2)η_j, mass m ε(x). This is the spatial counterpart of the 4D Dirac–Kähler sea, with 2 Dirac tastes, all of exact mass m (no doublers). The 4D Euclidean counted flavour has 4 Dirac tastes. So comparisons are made per Dirac taste.
- **Entropy.** Cut normal to x. Bloch-reduce on a 2×2 transverse cell (4 components per x-site), with an open chain of L sites in x and the cut in the middle. S(k⊥) comes from the eigenvalues of the restricted correlation matrix. S/A is the average over the reduced transverse BZ divided by the cell area 4. The transverse grid is mapped, p = u − 0.9 sin u, per axis.
- **Flavour sums.** Responses are linear in the flavour weights: S_design = Σ w_i S(m_i), with the GC119 weights. The large lattice terms (∝ STr 1 and STr M²) cancel, so the weighted S/A is finite and universal.
- **Same designs as GC119** (physical 0.1, 0.2, 0.3; PV 0.4–0.8): M6, M4ln and both, plus the post hoc tuned mix (Π(0) = 0), which is reported but not scored. The same designs are also run at μ = 0.05, with all masses halved.

## Development (pre-run, 0.08 core-h, `src/exgc120_dev.py`)

- The code converges. S/A at m = 0.05 / 0.1 / 0.2 agrees to 4e-9 between (N 20, L 100) and (N 28, L 160).
- A fit s₀ + α m² ln m² + β m² to those three masses gives **α = 0.0286 per KS field**. The continuum value is 2 × 1/(24π) = 0.0265, so the fit is 8% high, which is the size expected from m⁴ terms at m = 0.2.
- **Continuum link (derived in this plan from the heat kernel, Dirac a₁ = −R/3 per Dirac fermion).** Per Dirac taste, 1/(16πG) = Σ w m² ln m² / (96π²), so 1/(4G) = Σ w m² ln m² / (24π). The entanglement coefficient above is the same number, which is the continuum S = A/4G.
- **The engine's F(0) is consistent with F(0) = 1/(32πG) per counted flavour (4 tastes).** For the three GC119 designs, the measured F(0) / [STr m² ln m² / (48π²)] = 1.018 (M6), 0.993 (M4ln), 0.995 (both). So the frozen measured-G forecast is **S_KS/A = 2 × (1/4G per taste) = 4π F(0)**.

## Frozen forecasts (μ = 0.1)

| Design | STr m² ln m² | continuum S_KS/A = STr m² ln m²/(12π) | from measured G: 4π F(0) |
|---|---|---|---|
| M6 | 0.09788 | 2.596e-3 | 2.643e-3 |
| M4ln | 0.06775 | 1.797e-3 | 1.785e-3 |
| both | 0.04560 | 1.209e-3 | 1.203e-3 |
| tuned (post hoc, reported) | 0.08366 | 2.219e-3 | 2.238e-3 |

At μ = 0.05 the continuum values are exactly ¼ of these, because STr m² = 0.

## Scored predictions

| | Prediction | Prior |
|---|---|---|
| E1 | **Entanglement = 1/4G from our measured G.** For M6, M4ln and both at μ = 0.1, the weighted S_KS/A is within 10% of 4π F(0) from GC119. | moderate |
| E2 | **Continuum scaling.** S(μ = 0.05)/S(μ = 0.1) = 0.25 ± 8% for all three designs. | moderate–high |
| E3 | **Approach to the continuum.** For each design, \|S/A ÷ continuum − 1\| is smaller at μ = 0.05 than at μ = 0.1. | moderate |
| E4 | **Cut placement.** The two cut parities (between even/odd and odd/even x-sites) agree to 2% on the weighted S/A for all designs at μ = 0.1. | moderate |
| S1 | **Numerics (gate).** Weighted S/A changes by < 1% from N 28 to N 40, and by < 0.5% from L 120 to L 200 at the lightest mass. If S1 fails, E1–E4 are reported as unresolved. | high |

**Reported, not scored:** the tuned design; single-mass S/A(m) curves; the fitted α per KS field; physical-only (unregulated) S/A, which is lattice-dominated, with no forecast.

## Frozen reading

- **E1 passes (with S1).** In the CVM, the induced 1/G equals the vacuum's entanglement entropy per unit area, regulator-independently, with no fit. The vacuum stiffness found in GC108–119 and an "entanglement" picture of gravity are the same quantity in this model.
- **E1 fails, E2 and E3 pass.** The entanglement follows the continuum but our measured G does not. That would point to a lattice-specific part of F(0) (4D engine) and a problem in the GC119 G values.
- **E1 and E3 fail.** Lattice terms dominate at these PV masses; it needs lighter PV fields (larger L) before it can say anything.
- **E4 fails.** The weighted entropy depends on where the surface sits relative to the staggered cell. That is a lattice surface term the STr conditions do not cancel.

## Budget

- 12 distinct masses (0.05–0.4 in steps of 0.05, and 0.5–0.8) × 2 cut parities at N 28. Convergence checks at N 40 and L 200 on the weighted sums.
- Measured in dev: about 65 s per mass at N 28 and L 160 on one core; heavy masses use L 100.
- Estimate about 1.0 core-h. Requested cap 1.5, in-run stop at 1.4.

## Limits

- **Different regulator.** The entanglement uses a Hamiltonian staggered lattice, not the 4D Euclidean Dirac–Kähler engine that gave F(0). The match tests only the universal (regulator-independent) parts. A same-regulator test (transfer matrix of the 4D sea) is a possible later step.
- **PV entropies are formal.** Negative-weight PV fields are not states in a Hilbert space. Σ w S is the regulated entropy, as in the continuum literature, not the entropy of a physical subsystem.
- **Not yet an explanation of local rates.** A pass says G is entanglement per area. It does not derive the rate field. The emergence step (rates from cell counts, as in CDT) remains step 3 of the proposed sequence.
- In the continuum, S = A/4G for minimally coupled spinors is already known. The new content is that it holds for the CVM's counted vacuum and its measured G.

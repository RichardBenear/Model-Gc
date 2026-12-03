# EX-GC85 plan — does the vacuum of the counted matter give the firing rate its own field equation?

2026-12-03 | EXPLORATORY | Claude | PI go-ahead 2026-12-03 01:25 UTC ("let's go ahead with that suggested gc85"); this narrowed version chosen by the PI on a decision card at 01:31 UTC. Frozen before any run. Our construction; not LaViolette's Model G and not Chain Theory. Not Model Gc's carrier.

## Why, and what the paper step already settles

The goal is the mechanism of gravity. After 82–84, three pieces of the programme's gravity were in place: matter couples to a firing-rate field N, matter sources N, and N obeys a field equation with strength G. Working through them:

1. **The coupling is derived.** 37B's counting rule (a clock needs one site to fire, at rate N; a signal needs two, at rate N²) makes the local clock N per coordinate tick and the local ruler 1/N per link (light crosses a link in 1/N² coordinate time = 1/N local ticks). If matter obeys its flat-space physics in local clocks and rulers (equivalence principle), a term with a time derivatives and b spatial derivatives, in a cell of proper volume N⁻³ and proper time N dt, gets weight N · N⁻³ · N⁻ᵃ · Nᵇ. For the Skyrme terms (a, b) = (2, 0), (2, 2), (0, 2), (0, 4) this gives N⁻⁴, N⁻², 1, N², exactly the 75–84 weights.
2. **The source then follows by differentiation.** H(N) is a sum of terms homogeneous in N, so q = ∂H/∂N at N = 1 is each term times its degree (Euler): 4K₂ + 2K₄ + 0·E₂ + 2E₄ = ∫(T⁰⁰ + Tⁱⁱ). That N's source is ∂H/∂N, rather than another density, follows once N and matter share one conserved energy (70: the reciprocal rule conserves energy).
3. **Not derived: N's own field equation.** Every study since 51 gave N a hand-chosen Poisson/wave operator with a chosen κ = 4πG. Nothing in the substrate says why the firing rate resists gradients, with which sign, or how strongly.

So EX-GC85 asks about item 3, Sakharov's idea applied to the firing rate: **the matter fields' zero-point energy depends on N; does its N-gradient part supply N's field equation with the attractive sign and no mass term?**

## Model (frozen)

- Lattice: periodic cubic lattice of L³ sites, spacing h = 1 (lattice units), L = 16, 24, 32.
- Matter: a massless lattice scalar with the counting weights (the Skyrme pion sector at quadratic order: three copies). Lagrangian Σ_x [½ N_x⁻⁴ φ̇_x² − ½ Σ_links (φ_y − φ_x)²] (gradient weight 1, from item 1). A mass term ½m²φ² (a = b = 0, so weight N · N⁻³ = N⁻²) is a second case, m = 0.5.
- Background: static N_x = 1 + ε cos(k·x), k along a lattice axis, k = 2πj/L.
- Mode equation (coordinate time): ω² N_x⁻⁴ u_x = −(Δu)_x (+ m² N_x⁻² u_x). Vacuum energy (conjugate to coordinate time, the energy that adds to matter's H in the static functional): E_vac[N] = ½ Σ_n ω_n.
- Response: for δ_x = N_x − 1 = ε cos(k x), E_vac = E_vac[1] + ½ Π(k) Σ_x δ_x² + O(ε⁴) (the linear term vanishes for k ≠ 0). For uniform δ = ε, E_vac = E_vac[1] + A L³ ε + ½ Π(0) L³ ε² + O(ε³). Per-site flat zero-point energy e = E_vac[1]/L³.

## Readouts

- A (tadpole: the vacuum's own lapse charge, a cosmological-constant term), Π(0) (a mass term for N) and Π(k) − Π(0) (the gradient stiffness), by direct diagonalisation of the generalised eigenproblem. With k along x the problem separates in transverse momentum, so each case is L² one-dimensional L × L problems, exact. Second-order coefficients from symmetric differences E(ε) + E(−ε) − 2E(0) at ε = 0.01 and 0.02, Richardson-extrapolated to remove O(ε⁴).
- Stiffness K = lim [Π(k) − Π(0)]/k̂², with k̂² = 4 sin²(k/2), from the smallest three k.
- Screening length ℓ = √(K/Π(0)) if Π(0) > 0.

## Predictions (written before any run)

| | Quantity | Prediction | Basis |
|---|---|---|---|
| P1 | A, massless | 2e to 1e-9 relative | uniform N rescales every ω by N², so E_vac = N² E_flat (a code check, not physics) |
| P2 | Π(0), massless | 2e > 0, to 1e-6 relative; and Π(k) → 2e as k → 0 | same; a positive mass term for N |
| P3 | sign of K | **reported, not predicted**: K > 0 is the attractive sign (with matter's +q δ in the energy, minimising gives ∇²δ ∝ +q) | the open question |
| P4 | K(L) for L = 16, 24, 32 | changes by < 2% from 24 to 32 | the stiffness is a local (cutoff-scale) quantity |
| P5 | ℓ for the massless scalar | ≤ 2 lattice spacings | Π(0) ~ cutoff⁴ and K ~ cutoff², so without a counterterm N is screened at the lattice scale (37A-S2's huge mass term) |

**Readings, stated in advance:**
- *Induced attraction:* K > 0, L-independent. Then the substrate's vacuum does supply a gradient energy for N with the attractive sign, G_ind = 1/(8πK) per scalar species (in lattice units, ~h²: Sakharov's G ~ 1/cutoff²). The tadpole A and mass Π(0) are then the vacuum-energy problem (50's counterterm): the study reports them and does not claim to solve them.
- *Wrong sign:* K < 0. Then a bosonic vacuum does not stiffen N; a fermionic vacuum (−½Σω) would. That points to Stage 2 (the Wilson–Dirac matter of 48, with its counting weights written before running).
- *No local stiffness:* K drifts with L. Then N's response is non-local (log-type), and the induced picture needs a different readout.

**Decision rule.** If K > 0 and P4 holds: the record says the counted scalar vacuum gives N an attractive gradient stiffness of Sakharov size, and the mass/tadpole terms remain open. If K < 0: the record says bosonic matter alone cannot be the mechanism for N's field equation in this counting, and Stage 2 is proposed.

## Checks

- C1. Flat lattice (ε = 0): ω_flat(p) = 2√Σ sin²(p_i/2) reproduced by the eigen-solver to 1e-12.
- C2. Separate path: full 3D diagonalisation (no transverse separation) at L = 8 and 12 against the block method: Π(k) agrees to 1e-6 relative.
- C3. ε-scaling: second-order coefficient changes < 1e-3 relative between ε = 0.01 and 0.02 (before extrapolation).
- C4. Second-order perturbation theory for the k = 2π/L mode at L = 16 (sum over flat plane-wave pairs coupled by the cos background), against the diagonalisation: 1e-4 relative.

## Budget

L = 32 with k along x: 32² transverse blocks of 32×32 generalised eigenproblems per ε, about 1000 small diagonalisations, well under a minute. All cases together under 0.5 core-h, in the cloud. Cap: the 2 core-h exploratory default.

## Limits

Static N only (the N wave speed is not tested here). One loop, free fields; the Skyrme quartic terms do not enter at quadratic order around the vacuum. A lattice-scale result: the absolute G depends on the cutoff, as in Sakharov's argument. It does not address the tadpole (vacuum energy) beyond reporting it.

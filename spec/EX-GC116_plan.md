# EX-GC116 plan — spinor-coupled counted fermions: can the CVM keep its cancellations without the ghost?

2026-12-05 | EXPLORATORY | Claude | Richard closed GC113–115 at 19:34 UTC and said "Go to the next step". Stage A below is the paper screen. **Stage B needs its own go-ahead and cap** (requested: 1.5 core-h). CVM, our construction.

## Why

GC115 showed that the counted Dirac–Kähler (DK) fermion is a negative-norm field in the tensor channel. It couples to the metric as differential forms, which are integer spin, while having Fermi statistics. Its Weyl coefficient is c = −56, against +24 for four Dirac spinors. The CVM's Hodge-form bosons are healthy (c = +56 per real boson). Positivity therefore needs fermions that couple to the metric as spinors.

## Stage A — paper screen (done in this plan)

**A1. The algebra exists on our lattice.** The 16 cochain components of one unit cell carry two commuting Clifford algebras:
- L_μ = E_μ + E_μᵀ (left multiplication), and
- R_μ = (E_μ − E_μᵀ)Γ (right multiplication, the "taste" index),

where E_μ is the flat wedge matrix of `exgc104.lat(4)` (the same signs as d). Checked numerically: {L_μ, L_ν} = {R_μ, R_ν} = 2δ_μν and [L_μ, R_ν] = 0, exact. So form space = spinor ⊗ taste, cell by cell.

**A2. The spinor coupling.** In the continuum the DK operator with Hodge coupling acts with the spin connection on both indices: ∇Φ = ∂Φ + ¼ω^{ab}[γ_ab, Φ]. The spinor coupling acts on the left index only. So

D_spin = D_Hodge + V_R,  with V_R = ¼ ω_μ^{ab} L^μ R_{ab}  (R_ab = ½[R_a, R_b]),

with the vierbein in symmetric gauge, e = 1 + h/2, and ω linear and quadratic in h. V_R is anti-Hermitian, like D. Consequences:
- **Uniform term unchanged.** A constant metric has ω = 0, so Π(0) is exactly the Hodge value. GC113's STr cancellation of the uniform term (C: STr M⁰,², ⁴ = 0) is kept.
- **Spectral weight.** The continuum Weyl coefficient becomes +24 per flavour (four Dirac spinors). With healthy bosons, every field then has ρ ≥ 0, so the sub-threshold ghost from GC114 is removed, provided the local terms behave (below).
- **The cost: uncancelled lattice-scale terms.** V_R acts on fermions only; the form bosons have no taste index. Its mass-independent (lattice-scale) contributions no longer cancel through STr 1 = 0:
  - (i) a stiffness ΔK_UV per fermion flavour, of Sakharov size ~ 1/(16π² a²), which would set G at the lattice scale instead of at μ²;
  - (ii) a q⁴ local term Δa_UV. If Δa_UV > 0 it can put a zero of F(−ω²) at ω² ~ F(0)/Δa, which is a ghost at that scale.
  - Whether (i) is **isotropic** is the decisive question. GC106 found the single-flavour lattice-scale tensor sector strongly anisotropic (off-axis speeds 0.55–0.89), and the CVM's cancellation was what removed that.
- **Mechanism reading.** Counting cells alone (forms) gives the wrong spin–statistics pairing. A healthy counted vacuum needs frame data (a vierbein, a spin structure) on the substrate, not just a metric.

## Stage B — lattice test (needs go-ahead)

- **Engine.** GC108's `respEw` (Whitney, a = 0.9) with the extra vertex V_R. Its Bloch matrices use per-axis averaging (1 + e^{ip})/2 across cell offsets, the same placement as the Whitney cross terms. Linear and quadratic pieces in h, profile cos(q·y). The time component is included.
- **Checks (S).**
  - S1: Π(0) with V_R equals the Hodge Π(0) to ≤ 1e-12.
  - S2: V_R anti-Hermitian, and the operator reduces to Hodge when ω = 0.
  - S3: grid, L = 20 vs 24 at one point, ≤ 0.5% on the reported balanced quantities.
- **Predictions.**
  - **P1, sign flip.** The single spinor-coupled flavour's log-mass coefficient gives c_eff = +24 ± 3, from F′(0) at m = 0.05–0.3 (five masses, Q ≤ 0.03), the same method as GC115.
  - **P2, no sub-threshold ghost.** For spectrum C (spinor fermions μ, 2μ, 3μ; Hodge bosons as before; μ = 0.1), F′(0) < 0 and F(−ω²) > 0 for all ω < 2μ (degree-4 fit, GC114 window).
  - **P3, positive G.** F(0) > 0 for the same spectrum.
  - **P4, isotropy of the new lattice-scale stiffness** (the risk). Tensor speeds along [100], [110] and [111] (both polarisations, as in GC108) are within 5% of 1. Prior: low, given GC106.
- **Reported, not scored.** ΔK_UV and Δa_UV per flavour; G in lattice units versus μ²; the one-G ratio 2K₊/K_N.
- **Frozen reading.**
  - P1–P3 pass and P4 passes: a healthy counted vacuum with one light cone is possible with spinor-coupled fermions.
  - P1–P3 pass and P4 fails: positivity and isotropy pull against each other. The next step is a boson sector with a matching lattice-scale term, or a different fermion discretisation.
  - P1 fails: the V_R construction is wrong; fix it before reading the rest.
- **Budget.** About 30 s per response at L = 20.
  - P1: 5 masses × 4 momenta.
  - P2–P3: 6 flavours × 9 momenta.
  - P4: 6 flavours × 3 directions × 2 polarisations × 2 momenta.
  - L = 24 grid point.
  - Total ≈ 1.2 core-h. **Cap 1.5 core-h**, in-run stop at 1.4.

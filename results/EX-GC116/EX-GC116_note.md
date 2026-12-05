# EX-GC116 note — spinor-coupled counted fermions remove the ghost

2026-12-05 | EXPLORATORY | Claude | PI CLOSED 2026-12-05 20:40 UTC | [Plan](../../spec/EX-GC116_plan.md) (Stage A committed before the run) | PI go-ahead for Stage B on decision card 19:44 UTC, cap 1.5 core-h; used **0.67 core-h** (55 records, in-run stop not reached). Cloud, Linux, Python 3.13.18, numpy 2.5.3. CVM, our construction.

## Result first

**Coupling the fermions to the metric as spinors removes the ghost, keeps the uniform-term cancellation, and the tensor sector comes out nearly isotropic. All checks and all four predictions pass.**

- **P1, sign flip.** A single spinor-coupled flavour has Weyl coefficient c = **+23.6** (prediction +24 ± 3). The same fermion with Hodge coupling gave −56.
- **P2, no ghost.** Spectrum C (spinor fermions μ, 2μ, 3μ; Hodge bosons; μ = 0.1) has F′(0) < 0, and F(−ω²) stays positive for all ω < 2μ. It is smallest at ω → 0. F(Q) now falls with Q (0.992 F(0) at Q = 1.5μ), as positive-norm matter should.
- **P3, positive G.** F(0) = 0.0625 > 0.
- **P4, isotropy.** Tensor speeds: [111]× 0.974, [110]+ 0.983, [110]× 0.978. All are within 5% of 1; the prior was low.

**What changed, as Stage A predicted.** The spinor term acts on fermions only, so its lattice-scale stiffness no longer cancels against the bosons. Each fermion flavour gains ΔK ≈ 0.021, and F(0) rises from 1.1e-5 (Hodge C) to 0.0625. Newton's constant is now set by the lattice spacing, not by the matter mass: the Planck length is of order the lattice spacing. The extra q⁴ term is negative (F′(0) per flavour −0.0215 versus −0.0112), which is the safe sign: it cannot create a zero of F(−ω²).

## Scores (registered, not re-scored)

| | Prediction | Result | Verdict |
|---|---|---|---|
| S | Π(0) unchanged ≤ 1e-12; V_R anti-Hermitian; taste check; grid L 20 → 24 ≤ 0.5%; imag ≤ 1e-12 | 0; 7e-18; taste residual O(t³) (5e-8 vs 5e-3); 5.6e-7; 2.6e-18 | pass |
| P1 | single flavour c_eff = +24 ± 3 | +23.60 (fit a + s ln m + b m², 5 masses, residual 5e-7) | pass |
| P2 | C: F′(0) < 0 and F(−ω²) > 0 for ω < 2μ | F′(0) = −2.32e-4 (per x); min F(−ω²) = F(0); no zero | pass |
| P3 | F(0) > 0 | 0.0625 | pass |
| P4 | speeds within 5% of 1 | 0.974, 0.983, 0.978 | pass |

The grid check passes easily, because F is now dominated by the lattice-scale stiffness, which converges quickly. It does not test the small μ-dependent parts as hard as GC114's grid check did.

**Separate recompute** (`src/exgc116_recompute.py`): it solves the weights afresh and uses a three-point F′(0). It gives c_eff = 22.4 with a plain a + s ln m fit; the scorer gives 23.6 with the m² term, so the m² term matters at the 5% level. The Chebyshev fit of balanced C gives the same F(0) and F′(0) and finds no real-frequency zero below 2μ.

## The spinor term

- **Algebra.** The 16 cochain components of a cell carry commuting Clifford algebras: left L_μ = E_μ + E_μᵀ and right ("taste") R_μ = (E_μ − E_μᵀ)Γ. This is exact.
- **The term.** D_spin = D_Hodge + V_R, with V_R = −¼ ω_μ^{ab} L^μ R_ab. ω_μab = ½(∂_b h_aμ − ∂_a h_bμ) in symmetric vierbein gauge, lattice derivative 2 sin(t/2), placed at the hypercube centre.
- **Checks.** V_R cancels the taste-dependent part of the Hodge vertex to O(t³). That fixed the sign before the run, independently of P1. V_R vanishes for a constant metric, so the uniform term is exactly GC113's.
- **What is left out.** The second-order part of V_R has no zero-transfer component for a single cosine profile, so contact terms are unchanged.

## Implementation choices and disclosures

These were fixed before the run and logged:
- P4 at q = 0.01 along GC108's channels. [100] is exact by hypercubic symmetry; [111] + equals × by threefold symmetry.
- Boson inputs reuse GC114 and GC113 Hodge records (same engine and grid).
- Q = 0 fermion values come from earlier records, because V_R vanishes there.

**One fix during the run.** The P1 point at m = 0.15, L = 20 needed a Q = 0 record that no earlier study had. I added one job (22 s) after the main run, before scoring.

## Caveats

- **The graviton is still slightly tachyonic.** GC113's wrong-sign uniform term is unchanged (Π(0) = −9.8e-8), but relative to the new stiffness it is about 600 times smaller: m_g ≈ 0.013μ, about 1e-3 in lattice units.
- **The anisotropy is a lattice-scale property.** The 2–3% deviations will not shrink as μ → 0. They are set by the cubic lattice and the V_R placement.
- **Not computed here.** The one-G ratio 2K₊/K_N (lapse channel) and the full gauge identity HG.
- **Only the zero-spatial-momentum Lorentzian test was redone.** That is enough for the sign of the spectral weight, since ρ ≥ 0 for every field.

## What this means

- **Mechanism.** A counted vacuum can be healthy (no ghost), keep the uniform-term cancellation, and give a nearly isotropic tensor sector with G at the lattice scale. The price is frame (vierbein) data on the substrate: counting cells gives the metric, but the fermions need a local frame to couple as spinors.
- **The trade.** The CVM's G was a μ² Sakharov term tied to the mass splittings. With spinor coupling, G comes from the lattice scale, as in Sakharov's original induced gravity with a physical cutoff.
- **Next candidates.** The one-G check (lapse channel K_N with V_R, since GR needs 2K₊/K_N = 1/4); the full gauge identity HG with V_R; and how the 2–3% anisotropy depends on the V_R placement.

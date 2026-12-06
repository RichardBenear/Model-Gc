# EX-GC118 note — Pauli–Villars-regulated spinor fermions give linearised GR below the cutoff

2026-12-05 | EXPLORATORY | Claude | PI CLOSED 2026-12-05 22:21 UTC ("close gc118 and gc119") | [Plan](../../spec/EX-GC118_plan.md) (committed before the run) | PI go-ahead 20:45 UTC, default cap 2 core-h; used **1.18 core-h** (84 records, in-run stop not reached). Cloud, Linux, Python 3.13.18, numpy 2.5.3. CVM, our construction.

## Result first

**All six predictions pass.** Physical spinor-coupled fermions (μ, 2μ, 3μ) plus three heavy spinor-coupled Pauli–Villars (PV) fields, with weights fixed by STr 1 = STr M² = STr M⁴ = 0 and no Hodge bosons, give the following below the PV scale:
- **Positive-norm matter, no ghost.** F′(0) < 0, and F(−ω²) > 0 for all ω < 2μ.
- **Positive G, as forecast.** F(0) = 3.096e-4, against 3.1e-4 forecast from GC116's single-flavour data.
- **One G.** 2K₊/K_N = **0.2447** (GR 0.25; −2.1%).
- **One light cone.** Tensor speeds 0.982, 0.987, 0.985.
- **Gauge identity on the balanced sum.** Full H g on all ten components: residuals 2.6% (ξ_t) and 4.6% (ξ_y) of the tensor stiffness, at L = 16. The TT + and × stiffnesses agree to 0.5%.
- **Covariance improves as the PV fields get lighter** relative to the lattice. The one-G ratio is 0.2447 for set A (PV 0.4–0.6) and 0.2390 for set B (PV 0.6–0.9).

The CVM's Hodge-form bosons are no longer needed. The vacuum is ordinary PV-regulated induced gravity built from counted spinor fermions. G is set by the PV scale (K ∝ STr M² ln M²), not by the lattice spacing and not by the matter mass.

## The main remaining problem: a tachyonic graviton mass

The uniform term does not cancel well: balanced Π(0) = −2.75e-5. Relative to the stiffness, that is a wrong-sign graviton mass of about **3μ** (m_g ≈ 0.30 in lattice units).
- **Cause.** STr M⁰,², ⁴ = 0 removes the polynomial lattice pieces, but the PV masses (0.4–0.6) are large enough that higher terms (M⁶ and beyond, and lattice m-dependence) survive. They are amplified by weights of ±11.
- **Consequence.** It is a long-wavelength tachyonic instability of the metric at scales beyond about 1/m_g, a cosmological-constant-type fine-tuning problem.
- **Fixes to test.** Add a fourth PV field and impose STr M⁶ = 0 as well. Lower the PV masses (larger lattices). Or tune one PV weight so the measured Π(0) is zero, which is an explicit counterterm.

## Scores (registered, not re-scored)

| | Prediction | Result | Verdict |
|---|---|---|---|
| P1 | F(0) > 0 (forecast ≈ 3e-4) | 3.096e-4 | pass |
| P2 | F′(0) < 0 and F(−ω²) > 0 for ω < 2μ | F′(0) = −1.51e-5; no zero; min F(−ω²) = F(0) | pass |
| P3 | 2K₊/K_N = 0.25 ± 5% (set A) | 0.2447 | pass |
| P4 | \|ratio − 0.25\| smaller for A than B | 0.0053 vs 0.0110 | pass |
| P5 | balanced gauge residual ≤ 5% (set A, L = 16) | 2.6%, 4.6% | pass (the second is close to the bound) |
| P6 | speeds within 5% | 0.982, 0.987, 0.985 | pass |

Imaginary parts are ≤ 2.2e-17.

**Separate recompute** (`src/exgc118_recompute.py`): least-squares weights, K₊ written out by hand, a Chebyshev fit with numpy roots, and gauge residuals re-normalised. It reproduces every number to ≤ 1e-8 relative.

## Caveats

- **Gauge check at L = 16 only.** It was run at a coarser grid than the rest, for cost. Its 4.6% is close to the 5% bound.
- **One physical scale.** Only μ = 0.1 and one PV pattern per set were tested.
- **The ghost test covers only ω < 2μ.** That is the GC114 continuation window. The PV fields carry negative weight above 2 × 0.4 = 8μ by construction, and that is the cutoff.
- **The tachyonic mass term (above) is large.** As things stand it would dominate gravity at distances beyond about 3 lattice spacings in units of 1/μ.

## What this means for the mechanism goal

A counted lattice vacuum of spinor-coupled fermions, regulated by heavy partners of the same kind, induces linearised GR below the regulator scale: one G, one light cone, gauge invariance and positive-norm matter, each to a few per cent. Two ingredients beyond counting are needed:
- **frame (vierbein) data**, so the fermions are spinors;
- **a regulator sector** whose negative-norm states sit at the cutoff.

The remaining open problem is the uniform (cosmological-type) term. It needs either STr M⁶ = 0, lighter PV fields, or an explicit counterterm.

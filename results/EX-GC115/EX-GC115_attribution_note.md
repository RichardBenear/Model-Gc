# EX-GC115 note — which fields carry the CVM's negative tensor weight?

2026-12-05 | EXPLORATORY, post hoc | Claude | PI CLOSED 2026-12-05 19:34 UTC | No new lattice compute (GC114 records only); development of the direct real-frequency check used 0.17 core-h. Richard chose this check on a decision card (18:55 UTC). CVM, our construction.

## Result first

**The negative spectral weight behind GC114's ghost comes from the Dirac–Kähler fermions, not from the Hodge-form bosons.** This reverses the attribution in the GC114 note and in the Codex review of GC113–114. The ghost itself is unchanged.

The single-flavour kernel's log-mass coefficient gives each field's Weyl-squared (c-type) coefficient. The measured value is **c = −55.99**, against **−56** predicted for our fermion: minus two copies of the massive form fields of degree 0–3. Four ordinary Dirac spinors would give **+24**. Positive-norm fields always have c > 0.

So the counted Dirac–Kähler fermion, which couples to the metric as differential forms (integer spin) but has Fermi statistics, is a negative-norm field in the tensor channel. That is the spin–statistics theorem at work. The CVM bosons are exactly the physical massive forms, with normal statistics and positive norm.

## Method

- **Data.** From GC114's single-flavour records (unit-norm xy tensor, momentum along t), F(Q²) = [Π(Q) − Π(0)]/(2Q̂²) on Q ≤ 0.03, quadratic fit, giving F′(0) for nine flavour masses 0.05–0.306 (largest L available for each).
- **Fit.** F′(0) = a + s ln m + b m². The fit gives s = −0.0029547, with residuals ≤ 3e-6 on values of about −0.01. Without the m² term, c = −55.4.
- **Continuum.** A field whose one-loop action has W ⊃ (c/120)(1/16π²) ln m ∫C² (heat-kernel a₂; c = 1 for a real scalar, 6 for Dirac, 13 for a massive vector) gives s = c/(120·16π²), using ∫C² = ½∫h^TT □² h^TT. Equivalently, F′(0) = −∫ρ/s³ ds, which becomes more negative as m falls when ρ > 0. The measured F′(0) becomes less negative instead.
- **Prediction for our fermion.** −ln det(D_g + m) = −½ Σ_k ln det(Δ_k + m²). The Hodge decomposition writes this as −2 × (massive k-forms, k = 0…3), plus local terms. The c values are 1 + 13 + 13 + 1 = 28, so the prediction is −56.
- **Consistency with GC114.** By STr 1 = STr M² = 0, the balanced F′(0) is s · Σ w ln m. This reproduces GC114's measured value to +0.34% (C, μ = 0.1), +0.21% (A) and −0.32% (C, μ = 0.05). So the whole net negative weight in GC114 is this one coefficient.

Script `src/exgc115_attrib.py` → `results/EX-GC115/attribution.json`.

## Corrections to earlier statements

- **GC114 P0** (single fermion F′(0) < 0, "positive-norm control") passed because of a large mass-independent lattice term (a ≈ −0.018), not because of positivity. The registered score stands; its reading as a positivity control was wrong.
- **GC114's frozen interpretation**, my comments on the Codex review, and the review's step 2 ("physical bosons") put the problem on the bosons. The bosons are fine. The fermions are the problem.

## Direct real-frequency check (development only)

`src/exgc115.py` evaluates Π at Q = iω using a contour shifted by Q/2 and analytic adjoints. It reproduces `exgc108.respEw` exactly at real Q, and continues consistently at small imaginary Q (imaginary parts ≤ 4e-17).

At ω = 1.3μ (C, μ = 0.1) the balanced F(−ω²)/F(0) is +6.1, −13.2 and −0.57 at L = 12, 16 and 20, so it is not converged. The lightest fermion behaves like a mass of √(m² − ω²/4) on the shifted contour, which would need about L = 40. Paused by decision. Records are in `results/EX-GC115/dev/`.

## What this means

- **The tension remains, but moves.** The exact lattice cancellation behind GC107–112's isotropy came from bosons and fermions sharing one Hodge operator. Positivity now requires fermions that couple to the metric as spinors (vierbein and spin connection), not as forms, which breaks that sharing.
- **Mechanism question.** Can a counted lattice fermion with spinor-type metric coupling, plus the (healthy) form bosons, keep STr 1 = STr M² = STr M⁴ = 0, a positive G, and an isotropic tensor sector? Options to screen on paper: staggered or reduced-DK fermions with a vierbein coupling on one index only; or all-bosonic sectors cancelled differently.
- **Earlier induced-gravity results.** GC85–GC92's lapse (N) stiffness from DK fermions is a scalar channel and is not directly affected. It should be re-examined in the light of this result.

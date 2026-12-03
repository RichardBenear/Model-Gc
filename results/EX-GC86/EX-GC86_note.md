# EX-GC86 — a stated vacuum rule for the firing rate, and the field it gives around a source (results)

2026-12-03 | EXPLORATORY | PI CLOSED 2026-12-03 (Richard: "close 85, 86") | Claude | Plan `spec/EX-GC86_plan.md` (PI go-ahead 2026-12-03 01:46 UTC; frozen before the run). Cloud container (Linux, Python 3.13). 5 CPU-seconds against a 2 core-h cap. Our construction; not LaViolette's Model G and not Chain Theory.

## Conclusion first

- **One stated rule, local normal ordering (LNO), turns the counted vacuum into a Newtonian firing-rate field.** The rule: a site's zero-point energy is counted against the vacuum of a uniform substrate firing at that site's own rate. With it, a smooth localised source gives 1 − N = Q/(4πK r) outside the source to within 1–2% at r = 6–10 (P5), where K is 85's stiffness [Correction after the Codex review: the 1–2% is against the **periodic** lattice Poisson field (zero box mean, images, compensating background), not the isolated Q/(4πK r); against the isolated point potential the ratio is 0.48–0.19. Gradients (force on a weak probe) agree with periodic Poisson to 0.3–1.1%. Also, Q = 1 is a linear-response normalisation: taken literally it gives N(0) = −0.30, which no firing rate can be. The ratios do not depend on Q; a physical weak source (Q ≈ 0.01) and the full nonlinear energy remain untested]. Without it, the field at r = 8 is 10⁴ times smaller (P6).
- **Nothing else is left over.** The rule was built from uniform N, so it removes the uniform tadpole and mass term by construction (said in the plan). The tested part: at long wavelength the non-uniform response joins the uniform one, with a remnant of 4.7e-6 (massless) and 1.7e-7 (m = 0.5) of the mass term at L = 32, falling with box size (P1). So LNO behaves as a local rule for both a massless and a massive species, though the massive field's uniform dependence is not N² [Correction after the Codex review: a three-mode intercept supports a smooth long-wavelength response but cannot prove exact locality. Uniform data also cannot tell LNO from a subtraction with an extra gradient term that vanishes at uniform N and changes K; choosing to subtract only the local uniform energy is itself physical content].
- **Real matter still sources N, with GR's weight.** A single quantum's lapse charge is q = ω(2 − m²/ω²), which is E(1 + v²) = ∫(T⁰⁰ + Tⁱⁱ): q/E = 1 for a particle at rest, 2 for a massless one (P4, to 5e-11) [Correction after the Codex review: on the lattice the second term is λ(p)/ω², not the group velocity squared (sin p/ω); at p = (π, 0, 0), m = 0.5 the group velocity is 0 but q/ω = 1.94. The E(1 + v²) reading holds at long wavelengths only. P4 is a uniform-N derivative, exact by the scaling ω² = N⁴λ + m²N²]. LNO subtracts only the zero-point energy, so it leaves this untouched.
- **The renormalised energy is positive** for 20 random profiles, massless and massive (P3).
- **Meaning for the mechanism.** With counting (37B), the equivalence principle and LNO, a free field's own vacuum supplies the firing rate's static field equation: attractive, 1/r, G = 1/(4πK) ≈ 2.8 per species in lattice units, sourced by T⁰⁰ + Tⁱⁱ. LNO is chosen, not derived. It has a natural reading (energy is measured against the local ground state), but nothing in the substrate yet says why it should hold. This is one boson species, static, one loop.

## Scores (registered, not re-scored)

| | Quantity | Prediction | Result | |
|---|---|---|---|---|
| P1 | remnant a/Π(0), L = 32 | \|·\| ≤ 1e-5 | 4.7e-6 (m = 0), 1.7e-7 (m = 0.5); L = 16, 24: 7.0e-5, 1.5e-5 (m = 0) | pass |
| P2 | K vs 85 (m = 0, L = 32) | equal to 1e-6 | 0.0285565 vs 0.0285565 (same code path) | pass (check) [Codex: against the plan's rounded 0.028556 the difference is 1.7e-5; read as reproducibility against 85's full-precision value] |
| P3 | min E_ren over 20 profiles | ≥ −1e-10 (m = 0); m = 0.5 reported | +0.029 (m = 0), +0.013 (m = 0.5) | pass |
| P4 | q_p/ω_p vs 2 − m²/ω_p² | 1e-6 | 5.6e-12 (m = 0), 4.8e-11 (m = 0.5); q/E spans 1.000–1.980 at m = 0.5 | pass |
| P5 | δN/δN_ref, r = 6–10, axis and face diagonal | 0.95–1.05 | 0.981–0.990 | pass |
| P6 | \|δN_unsub/δN_sub\| at r = 8 | < 0.01 | 1.1e-4 | pass |

By the decision rule: **one stated rule, local normal ordering, turns the counted vacuum into a Newtonian firing-rate field (1 − N = Q/(4πK r) outside a source), keeps real excitations as sources with weight T⁰⁰ + Tⁱⁱ, and needs no other tuning for this species.** It does not derive why the substrate uses LNO.

## Field around the source (massless, L = 32, Gaussian σ = 1.5, Q = 1)

| r (axis) | 2 | 4 | 6 | 8 | 10 | 12 |
|---|---|---|---|---|---|---|
| δN_sub / δN_ref | 1.014 | 0.997 | 0.990 | 0.986 | 0.981 | 0.968 |
| δN_unsub / δN_sub | 3.5e-3 | 4.8e-4 | −4.4e-5 | −1.1e-4 | −2.4e-4 | −7.3e-4 |

The face diagonal gives the same ratios at the same r to 0.3%, so the field is isotropic. The 1–2% shortfall at r ≥ 6 is the gap between the frozen K₀ = 0.028556 (85's three-mode fit) and the stiffness at the box's smallest wavevectors: Π_ren/k̂² = 0.02879 at the lowest axial mode, which includes the small finite-box remnant of P1. Codex's larger boxes give 0.02873 (L = 48) and 0.02872 (L = 64) for that slope, so the infinite-volume K is probably about 0.0287, 0.5% above K₀. The unsubtracted field is screened: it is already 3.5e-3 of the subtracted one at r = 2 ~~and changes sign near r = 5.5~~ [Correction after the Codex review: the sign change comes from removing the zero Fourier mode (a uniform offset relative to a solve keeping the massive zero mode); it is not evidence of repulsion. The robust result is the 10⁴ suppression under the same boundary convention].

## Checks

- C1 kernel sum vs 85's block diagonalisation, axial modes j = 1–4, L = 32: **9.5e-6 relative, over the 1e-6 bound.** The absolute difference is ≤ 1.1e-8. Measured relative to the small subtracted Π_ren (0.0011 at j = 1), the diagonalisation's finite-difference noise (85's C3 level) exceeds the bound. I set the tolerance on the wrong scale.
- C2 kernel sum vs full 3D diagonalisation at L = 8, k = (1, 1, 0): **3.6e-5 relative, over the 1e-6 bound**; absolute 1.2e-6. This is the massless zero-mode round-off already seen in 85's C2 (about 2.5e-6 absolute in Π at L = 8). Neither failure affects a score: the sum and the diagonalisation agree to the diagonalisation's own precision, and Codex's 85 review reproduced the same sum against the saved data to 1.5e-7. [Codex 86 review: dropping the one exactly-zero eigenvalue before the square roots, the L = 8 full-matrix value is 0.033771101359 against 0.033771101382 from the sum, 6.7e-10. This diagnoses the C2 miss; the registered score stands.]
- C3 applying Π_ren to δN returns −q: 3.8e-17.
- C4 real-space conjugate-gradient solve of K₀∇²δN_ref = q against the FFT reference: 1.1e-15.

## Codex review (2026-12-03)

`review/EX-GC86_codex_review.md` (revision c5659db) accepts P1/P4/P5/P6 for what was measured and reproduces the field ratios and P6. Corrections applied above: the 1–2% is against periodic Poisson; Q = 1 is a linear normalisation (N(0) would be negative); the unsubtracted sign change is a zero-mode convention; P1 cannot prove exact locality or exclude an extra gradient term; E(1 + v²) holds at long wavelength only; C2 diagnosed (6.7e-10 with the zero eigenvalue dropped). Next, per Codex: (1) a real weak source (an excitation with its own charge), the full nonlinear energy, two amplitudes, and the force on a second probe; (2) the same frozen rule on the counted Wilson–Dirac fermion, to see whether attraction survives the project's matter content.

## Limits

- LNO is chosen, not derived. Its uniform cancellation is by construction. What the run tested is that nothing else is left, that matter still sources N, and that the static field is Newtonian.
- Static N, one loop, one free boson species, periodic box L = 32 (r ≤ 12), lattice units (G ~ h²).
- Not tested: N's time dependence (wave speed 1, needed by 37C), fermions (opposite-sign zero-point energy; LNO would apply to them too, but their stiffness may have the other sign), interacting matter, and the shift and tensor sectors.

## Files

`src/exgc86.py` (T1–T5, C1–C4; uses `src/exgc85.py`); `results/EX-GC86/EX-GC86_results.json`, `run.log`.

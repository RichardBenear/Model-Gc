# EX-GC87 — does the firing-rate attraction survive the counted fermion? (results)

2026-12-03 | EXPLORATORY | PI CLOSED 2026-12-03 (Richard: "close 87-89", 13:17 UTC) | Claude | Plan `spec/EX-GC87_plan.md`, Revision 1 (after the Codex plan review; PI go-ahead 2026-12-03 02:07 UTC). Cloud container (Linux, Python 3.13). 0.11 core-h (395 CPU-s) against a 2 core-h cap. Our construction; not LaViolette's Model G and not Chain Theory.

## Conclusion first

- **Yes. The counted fermion stiffens the firing rate too, and strongly.** With the frozen counting weights and the same vacuum rule as 86 (local normal ordering), one Wilson–Dirac fermion gives a positive long-wave stiffness K_f = 0.385 (m = 0.2) and 0.345 (m = 0.5) at L = 32, about 13 times one real scalar's K_s = 0.0286.
- **Classification for the programme's matter (three pion-like scalars plus one fermion): positive** for both masses. The registered sensitivity interval for K_tot = 3K_s + K_f is [0.4703, 0.4710] (m = 0.2) and [0.4300, 0.4305] (m = 0.5): three fits, two box sizes and the comparator error, all far from zero [Correction after the Codex review: I added the absolute comparator error to K directly, without dividing by k̂²; propagated properly it is about 1e-8 / 0.0385 ≈ 3e-7 in K, still negligible. The summary block was produced by an inline aggregation step, now committed as `src/exgc87_summary.py`].
- **No negative mode anywhere on the axis.** The combined response is positive for every axial wavevector up to the zone edge at L = 32 (smallest value 0.0166, at the longest wavelength); the fermion alone is positive at every mode too.
- **The massless bound holds, as Codex proved it must** (F0): the subtracted massless sea energy is positive for all 10 random profiles (0.44 to 10.5). The massive cases, which the proof does not cover, are positive as well (0.18 to 10.0).
- **The fermion is dust at rest and sources T⁰⁰ + Tⁱⁱ** (F2): one quantum's lapse charge is q/E = 1 at rest and approaches 2 at high momentum, matching ∂ln ω/∂N = 2 − m(m + rW)/ω² to 2e-11, and the real-space Hamiltonian gives the same range independently.
- **Meaning for the mechanism.** The opposite-sign fermion vacuum does not weaken the attraction; it adds to it [Codex: it adds to the **stiffness**; with the 86 normalisation a stiffer N means a **weaker** field per unit charge (smaller G), with the attractive sign kept. The fermion is 80–82% of K_tot]. Both kinds of counted matter make the firing rate resist gradients, as in Sakharov's induced gravity, where fermions and bosons both add to 1/G. So with counting, the equivalence principle and local normal ordering, the matter content of the programme supplies N's static field equation with the attractive sign and G = 1/(4π K_tot) ≈ 0.17–0.19 in lattice units. Still assumed: the vacuum rule itself, and the site weight of the Wilson on-site term (chosen so that uniform N is an exact rescaling). Still untested: the time dependence of N and interacting matter.

## Scores (Revision 1, not re-scored)

| | Quantity | Prediction | Result | |
|---|---|---|---|---|
| F0 | massless subtracted sea energy, 10 random profiles (L = 8, full matrix) | ≥ −1e-10 | min +0.441 | pass |
| F0 | massless Π_f,ren at every axial mode (L = 16–32) | ≥ −1e-9 | min +0.0160 (L = 32, j = 1) | pass [Correction after the Codex review: the run covered every axial mode only at L = 32; at L = 16 and 24 only j = 1–4. Codex completed the missing 12 with the same routine (0.605–1.593), all positive; massless positivity also follows analytically] |
| F1 | uniform-N spectrum vs the frozen formula (N = 1, 1.1; three masses) | 1e-12 | ≤ 1.5e-14 | pass |
| F2 | q/ω vs ∂ln ω/∂N per mode | 1e-8 | ≤ 1.6e-11; rest 1.000 (m > 0), 2.000 (massless) | pass [Correction: the massless "rest" value uses a non-zero momentum; at the exact zero mode the ratio is undefined. F2 is a uniform-lapse derivative; the T⁰⁰ + Tⁱⁱ reading holds at long wavelength and does not by itself establish universal coupling] |
| F3 | LNO remnant a/\|ε_f″\|, L = 32 | ≤ 1e-4 | 2.9e-7 (m = 0.2), 9.4e-8 (m = 0.5); massless 5.8e-7 | pass |
| F4 | K_f change L = 24 → 32 | < 2% | 0.06% (m = 0.2), 0.02% (m = 0.5); massless 0.10% | pass |
| **F5** | **sign of K_f** | reported | **positive**: 0.38533 (m = 0.2), 0.34482 (m = 0.5), 0.41810 (m = 0), L = 32 | |
| F6 | κ = K_f / (4K_s), per component | reported | 3.37 (m = 0.2), 3.02 (m = 0.5), 3.66 (m = 0) | |

**Decision (Revision 1 rule): K_tot = 3K_s + K_f is positive for both masses.** Held-out mode j = 4 against the fits: actual 0.223742 vs 0.223656 (three-mode) and 0.223643 (through zero) for m = 0.2; 0.200779 vs 0.200749 and 0.200745 for m = 0.5.

| m | K_f (L = 16, 24, 32) | K_tot interval | min combined axial Π (L = 32) |
|---|---|---|---|
| 0 | 0.41653, 0.41768, 0.41810 | [0.5022, 0.5038] | 0.0194 |
| 0.2 | 0.38430, 0.38509, 0.38533 | [0.4703, 0.4710] | 0.0181 |
| 0.5 | 0.34442, 0.34474, 0.34482 | [0.4300, 0.4305] | 0.0166 |

## Checks

- C1 flat spectrum (N = 1) vs h(k): ≤ 1e-14.
- C2 subtracted response, absolute: axial block vs full 3D real-space diagonalisation at L = 6 and 8: ≤ 1.6e-10. Off-axis k = (1, 1, 0) at L = 8, full 3D diagonalisation vs the momentum-space second-order calculation (divided differences of \|E\| over the flat band eigenvectors, no 3D eigensolve): 4.0e-10 (m = 0.2), 4.9e-10 (m = 0.5). Bound 1e-7.
- C3 ε-scaling before Richardson: ≤ 3.6e-5 relative.
- C4 ± symmetry of a modulated massless spectrum: 1.4e-13.

## What drives the size

The fermion's stiffness is about 13 scalars' worth, or about 3–3.7 per spinor component. The Wilson term, which removes the lattice doublers, gives the doubler modes cutoff-scale masses, and those modes weigh heavily in a cutoff-scale quantity like K. The run cannot separate the physical fermion's share from the doublers'. A different but still uniform-consistent placement of the Wilson weight could change K_f; the plan scoped that out.

## Codex review (2026-12-03)

`review/EX-GC87_codex_review.md` (revision bf23a61) accepts the positive combined stiffness at both registered masses. It recomputed the massive K_f directly in momentum space (no eigensolver, no finite amplitudes) at L = 24 and 32 and reproduced the fits to 1e-9 and every axial mode at L = 32 to 3.8e-8; face-diagonal, body-diagonal and zone-corner modes were also positive. Corrections applied above: F0's coverage at L = 16/24, F2's massless rest value, the interval widening and the aggregation script; stiffer N means weaker G. Its priority next: a controlled test of the Wilson on-site placement (frozen 3rN_x² vs the link-based (r/2)Σ N_xN_y over six neighbours, same uniform dispersion), with the Hessian binned by internal momentum to measure the cutoff share. A sign reversal would make the microscopic placement decisive; same signs with different sizes would show the attraction robust but its strength regulator-dependent. The source–probe force test remains separate.

## Limits

Free fields, one loop, static N. One Wilson parameter (r = 1) and one site rule for the Wilson on-site term. LNO is assumed (86), not derived. G is in lattice units (cutoff-scale, Sakharov). The force between two excitations, N's time dependence and interacting matter are separate questions.

## Files

`src/exgc87.py`, `src/exgc87_summary.py`; `results/EX-GC87/EX-GC87_results.json` (with a `summary` block per mass), `run.log`.

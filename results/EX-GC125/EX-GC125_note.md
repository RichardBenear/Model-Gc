# EX-GC125 note — exact spectral-weight test: the predictions pass, but the spinor tail is a vertex artefact

2026-12-08 | EXPLORATORY | Claude | [Plan](../../spec/EX-GC125_plan.md) (committed before the run) | PI go-ahead 18:36 UTC ("go ahead"), default cap 2 core-h. Used **1.36 core-h** (production, 165 records), plus 0.38 (post hoc T diagnostic, logged before running) and about 0.03 (development), so **1.77 in all**. Cloud, Linux, Python 3.13, numpy 2.x. PI CLOSED 2026-12-08 19:16 UTC ("close gc125"). CVM, our construction.

## Result first

**All three registered predictions pass.**
- **G0, resolution.** The correlator is resolved at every τ.
- **P1, the control discriminates.** The Hodge-coupled control changes sign after τ = 4 and has strongly negative Hankel eigenvalues: it shows the negative norm it is known to have.
- **P2, the spinor series look positive.** Spinor-coupled flavours (m 0.1, both polarisations; m 0.2) keep one sign for all even τ 4–30, and every Hankel window is positive semidefinite (min/max ≈ +2.6e-6).

**The P2 pass does not establish positive weight for the physical fermion pairs.** A post hoc check finds that for τ ≳ 8 the spinor correlator is dominated by a mass-independent power-law tail. That tail comes from the spinor vertex, not from fermion pairs:
- With the spinor term V_R, Π(Q) is not 2π-periodic in the external time momentum: Π(π + δ) − Π(π − δ) = −0.0126, against 1e-16 for the Hodge vertex.
- Inside the Brillouin zone Π is even (Π(−Q) = Π(Q) to 1e-15), so the restriction to (−π, π] has a kink at the zone edge. A kink at Q = π gives a 1/τ² tail on even τ that does not depend on the mass.

This tail has the same sign as the bulk of the spinor correlator, so it could hide a small negative contribution from the physical pairs.

**Reading.** The exact-lattice method works: it cleanly exposes the Hodge fermion's negative norm, which GC124's version could not. For the spinor fermion, the operator we have used since GC116 is a linearised, half-angle vertex that is not a genuine periodic lattice operator in time. It agrees with a proper one at small Q, which is why GC116–124's long-wavelength results are unaffected. But it cannot be tested for reflection positivity as it stands. The ghost-free claim is therefore still not established.

## Scores (registered, not re-scored)

| | Prediction | Result | Verdict |
|---|---|---|---|
| G0 | \|C(τ)\| ≥ 1e-10 \|C(0)\| for even τ ≤ 32; imaginary parts ≤ 1e-12 | smallest ratio 1.7e-9 (Hodge τ = 32); imag ≤ 1e-17 | pass |
| P1 | Hodge shows negative weight (sign flip vs spinor, or Hankel min < −1e-8 max) | sign flips at τ = 6 and stays opposite; Hankel min/max down to −1.8e5 | pass |
| P2 | spinor 0.1 ×, 0.1 +, 0.2 ×: one sign for even τ 4–30, all Hankel windows ≥ −1e-8 | one sign in all three; min/max +2.6e-6 in all three | pass |

The Ls 14 series agrees with Ls 12 to the digits shown (C(8) −3.413e-4 vs −3.414e-4).

## Post hoc: where the spinor tail comes from (not scored)

| series | C(4) | C(8) | C(16) | C(32) | E_eff at τ = 24 |
|---|---|---|---|---|---|
| spinor m 0.1 × | −1.52e-3 | −3.41e-4 | −9.86e-5 | −4.92e-5 | 0.035 |
| spinor m 0.2 × | −1.56e-3 | −3.51e-4 | −1.01e-4 | −5.05e-5 | 0.035 |
| Hodge m 0.1 × | −5.8e-5 | +2.2e-6 | +5.4e-8 | +8.8e-10 | 0.28 |

- **Not fermion pairs.** The spinor tail's effective energy at τ = 24 (0.035) is below the pair threshold 2m (0.2 or 0.4), and it is the same for m 0.1 and 0.2.
- **Not thermal.** A thermal (finite-T) term would decay like e^{−mT}. Instead C(T/2) · T² ≈ 0.20 at T = 32, 48 and 64 for both masses: a power law, which is what a zone-edge kink gives.
- **The kink is real.** It was measured directly (Π at Q = π ± δ, one extra evaluation per series): the spinor vertex jumps by −0.0126, the Hodge vertex is smooth to 1e-16. The size of the jump is consistent with the size of the tail.
- **Mass-independent pieces cancel in the balanced vacuum.** The tail is mass-independent, so the PV design's STr 1 = 0 removes it. That is also why it never showed in GC118–124. But it means the single-flavour test cannot isolate the physical continuum.

## Next step (suggested, not run)

Write V_R as a genuine periodic lattice operator in time. The half-angle factor 2 sin(t/2) with a centre phase becomes a forward difference with a periodic placement. Check that it agrees with the present vertex at small Q (to O(Q²)) and keeps GC116's Weyl coefficient +24. Then rerun this exact test unchanged, about 1.4 core-h. If the spinor correlator is then one-signed with positive Hankel windows, the paper can claim no ghost below the PV threshold.

## Files

`spec/EX-GC125_plan.md`, `src/exgc125.py` (engine `respT`, `run`, post hoc `diag`), `src/exgc125_score.py`, `src/exgc125_recompute.py` (direct cosine sums, leading minors, shifted Cholesky; it reproduces the signs and C values, and its Hodge minors and Cholesky also show negative weight), `results/EX-GC125/records/` (165), `diag/` (84), `EX-GC125_results.json`, `EX-GC125_recompute.json`, `run.log`.

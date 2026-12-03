# EX-GC89 — which Wilson weighting does the counting geometry pick? (results)

2026-12-03 | EXPLORATORY | PI CLOSED 2026-12-03 (Richard: "close 87-89", 13:17 UTC) | Claude | Plan `spec/EX-GC89_plan.md` with Revision 1 (Codex plan review). PI go-ahead 2026-12-03 03:15 UTC ("yes, run it"). Cloud container (Linux, Python 3.13, numpy 2.5.3, scipy 1.18.1; 4 workers). **0.10 core-h** (374 CPU-s, 129 s wall), against a 2 core-h cap. Our construction; not LaViolette's Model G and not Chain Theory.

## Conclusion first

- **The forecast held: the minimally coupled componentwise regulator C reverses the sign.** K_f(C) = −1.854 (m = 0.2) and −1.934 (m = 0.5), against the frozen −1.870 and −1.962 ± 0.15. K_tot = 3K_s + K_f is negative over its whole interval (H8 pass). The uniform firing rate is then **unstable** to long-wave static variations; this is not a repulsive force. ~~Short-wave modes are strongly negative too (smallest axial Π_ren −7.7).~~ [Correction, Codex 89 review: −7.7 is the fermion-only minimum over the scanned axial modes, not a total response. What negative K_tot establishes is that a weak, long enough static variation lowers the energy of uniform N; the resulting state, its time evolution and any force are unknown.]
- **The two covariant spinor versions disagree in sign.** Bochner (C_S, spin transport added): K_f = −1.818 (m = 0.2), negative, unstable. Lichnerowicz (C_L, the square of the spatial Dirac operator, which is the Bochner form plus R/4): K_f = **+2.661**. It is positive, with every axial mode positive (smallest 0.10), giving a conditional **G = 0.0290** in lattice units (m = 0.2). [Correction, Codex 89 review: only the axial modes at L = 32 were scanned, and 0.10 is the fermion-only minimum. Full 3D stability and a two-body force are untested.]
- **By the frozen interpretation (second case):** the sign of the induced stiffness depends on how the Wilson regulator couples to curvature. Models with identical uniform fermion physics give opposite static stiffness under different geometric extensions of the regulator. Counting plus covariance does not select one. This answers Codex's 88 question: neither 88 placement is the "locally constant spinor" rule, and the minimal one is unstable.
- **The family is exactly quadratic in θ.** Fitting through θ = 0, 1, 2 predicts the held-out θ = 0.5 and 1.5 to ≤ 1e-8. K_tot crosses zero at **θ₀ = 1.1238 (m = 0.2), 1.1120 (m = 0.5), 1.1334 (m = 0)**; the bracket over estimators and boxes is ±0.0002. 87's rule A (θ = 1) sits 0.11 inside the stable side.
- **For the mechanism.** 85–88's "attraction is robust" holds only for regulators with a particular curvature coupling. The induced-gravity route now needs a rule fixing how the substrate's regulator couples to curvature. That is the lattice version of Sakharov's ξR problem, and here it decides the sign, not just the size, of G.

## Scores (registered, not re-scored)

| | Quantity | Prediction | Result | |
|---|---|---|---|---|
| H1 | θ = 0, 1 reproduce 88's B, A K_f (L = 32) | 1e-8 relative | 0 (same arithmetic) | pass |
| H2 | uniform spectrum, all 7 rules | 1e-12 | 1.2e-14 | pass |
| H3 | Wilson operator on N^{−θ}·spinor, smooth 3D profile | 1e-12 | ≤ 1.7e-15 | pass |
| H4′ | Σα_iΓ_i = α·∇f; Γ anti-Hermitian | 1e-14 | 0, 0 | pass |
| H4a | Hermiticity (Wilson and full); U unitary | 1e-14 | 0, 0, 2.2e-16 | pass |
| H4b | local spin-frame change, L = 6: entrywise, eigenvalues | 1e-12 | 2.2e-15, 6.0e-14 | pass |
| H4c | −D̸² vs −D·D + R/4, refinement order | 2 ± 0.2 | 1.99 (residual 2.9e-3 → 1.8e-4; an R/4 error would leave ~0.6) | pass |
| H5 | route 1 vs exact-vertex route 2, θ = 1.5, L = 16, j = 1–4 | 1e-7 | 3.8e-8 (m = 0.2), 3.7e-8 (m = 0.5) | pass |
| H5s | C_S, C_L: block vs full 3D, L = 8, j = 1 | 1e-7 | ≤ 8.9e-11 | pass |
| H6 | LNO remnant a/\|ε_f″\|, θ = 1.5, L = 32 | ≤ 1e-4 | 7.2e-7 (m = 0.2), 3.3e-7 (m = 0.5) | pass |
| **H7** | **K_f(3/2)** | **−1.870 / −1.962 ± 0.15** | **−1.854 / −1.934** | **pass** |
| **H8** | **sign of K_tot(3/2), m = 0.2, 0.5** | **negative** | **negative: [−1.770, −1.768], [−1.850, −1.848]** | **pass** |
| H9 | massless repair (zero modes by degenerate perturbation) vs route 1, θ = 0, 1, L = 16 | 1e-7 | 1.0e-9, 3.8e-9 (a1 within zero space 4e-17; one-sided finite-amplitude checks agree to 2e-7) | pass |

Also checked: grouping symmetric transverse momenta is exact for C_S and C_L (9e-13, 0).

## Stiffnesses (L = 32; K_tot interval with same-mass comparator error)

| rule | K_f, m = 0 | m = 0.2 | m = 0.5 | K_tot, m = 0.2 | class | smallest fermion-only axial Π_ren, m = 0.2 (scanned modes) | G (m = 0.2) |
|---|---|---|---|---|---|---|---|
| θ = 0 (88 B) | 2.1843 | 2.1566 | 2.1335 | [2.2405, 2.2425] | positive | 0.083 | 0.0355 |
| θ = 0.5 | 1.7432 | 1.7222 | 1.7006 | [1.8072, 1.8080] | positive | 0.066 | — |
| θ = 1 (88 A) | 0.4181 | 0.3853 | 0.3448 | [0.4703, 0.4710] | positive | 0.015 | 0.1690 |
| **θ = 1.5 (C)** | **−1.7910** | **−1.8541** | **−1.9337** | **[−1.7703, −1.7683]** | **negative (instability)** | **−7.68** | — |
| θ = 2 | −4.8840 | −4.9961 | −5.1350 | [−4.9144, −4.9101] | negative (instability) | −2.95 | — |
| **C_S (Bochner)** | **−1.7521** | **−1.8185** | **−1.9037** | **[−1.7357, −1.7325]** | **negative (instability)** | **−7.68** | — |
| **C_L (Lichnerowicz)** | **2.6662** | **2.6605** | **2.6534** | **[2.7296, 2.7463]** | **positive** | **0.102** | **0.0290** |

Pooled-interval classes are the same. F4 (L = 24 → 32) ≤ 0.1% everywhere. The smallest-mode column covers all 16 axial modes for θ = 1.5, C_S and C_L, but only j = 1–4 for the other θ rows. ~~The m = 0 values are now backed by the repaired comparator (H9), which closes 88's failed massless check.~~ [Correction, Codex 89 review: H9 repairs 88's failed check for θ = 0 and 1 at L = 16 only. It does not validate the zero modes for θ = 0.5, 1.5, 2, C_S or C_L. The sign decision rests on the massive cases.]

## Readings (not scored)

- **Why C_L flips back.** R/4 in the Lichnerowicz form adds an on-site term (r/8)βR, which is second order in the wavevector. Its sea expectation (⟨β⟩ per site is large and negative for the Wilson sea) contributes at the stiffness order, as the on-site θ term does. Spin transport alone (C_S) changes K_f by only +0.036 from C. [Codex 89 review, independent long-wave check: for smooth N, R = 4NΔN − 6|∇N|², whose box integral is −10∫|∇N|². With the sea's ⟨β⟩ and the linear curvature vertex this predicts a C_L − C_S shift of 5⟨u₄⟩ − 2m⟨(1 − u₄²)/ω⟩ = 4.47846 (m = 0.2) and 4.55686 (m = 0.5), against the measured 4.4790 and 4.5571.]
- **The smallest axial mode** under C and C_S is the short-wave end (Π_ren ≈ −7.7 at j = 16), so the instability is not confined to long waves.
- ~~**A possible selection argument, for a separate study.** The flat Wilson term is (r/2)·(−∇²) = (r/2)(−iα·∇)², the square of the naive Dirac operator. If the substrate's regulator is defined as "a times the square of its own Dirac operator", the Lichnerowicz form follows, and it is the stable one. GC89 did not test that statement. Per Codex, a selection claim needs a separate physical argument.~~ [Correction, Codex 89 review: this holds only in the continuum. On the lattice, the square of the centred Dirac hop has symbol Σ sin²p_i, while twice the Wilson symbol is 2Σ(1 − cos p_i). At p = (π, 0, 0) these are 0 and 4, exactly where the Wilson term lifts the doublers that 88 found important. So "the regulator is the square of the hop" is false as stated. A selection argument must first say which discrete operator is squared and with what inner product. Choosing C_L because it is attractive would assume the conclusion.]

## Deviations

None. Revision 1 (before the run) narrowed C to "the componentwise candidate" and corrected Γ_i. The held-out quadratic residuals (≤ 1e-8) confirm Codex's exact-quadratic argument numerically.

## Limits

Free fields, one loop, static N, r = 1, LNO assumed. Three regulator geometries out of many; the 37B metric and the half-density identification are assumed. No force measured. G is in lattice units.

## Files

`src/exgc89.py` (`python src/exgc89.py`; `checks` for H2–H4d only); `results/EX-GC89/EX-GC89_results.json` (all rows, checks, summary, quadratic fits), `run.log`.

## Codex review (review/EX-GC89_codex_review.md)

Verdict: H7 and H8 are accepted for both massive fermions. Codex recomputed C by the flat-band projector route, independently of finite-amplitude diagonalisation, and refitted C_S and C_L from the saved modes:
- **K_tot:** C −1.76843 / −1.84805; C_S −1.73280 / −1.81807; C_L +2.74621 / +2.73908 (m = 0.2 / 0.5). Conditional G for C_L is 0.02898 / 0.02905.
- **Projector check:** the projector expansion relative to A changes the linear vertex's fourth component by −(1 − θ)d/2 and adds 2(1 − θ²)d u₄ to the direct curvature. It reproduces all 16 axial C responses at L = 32 to within 1.4e-7.
- **Crossing brackets:** θ₀ ∈ [1.12372, 1.12396] (m = 0.2) and [1.11191, 1.11208] (m = 0.5). These describe the specified family only.
- **Scope of the result:** GC89 is a counterexample to the idea that identical flat spectra plus the same vacuum subtraction fix even the sign of the induced stiffness. It leaves the microscopic choice open.

Corrections applied above (struck text kept): the fermion-only minimum modes and their sampling, the scope of H9, C_L's axial-only stability, and the false lattice "square of the hop" argument.

**Codex's next step.** Before any further stiffness scan:
1. Specify which discrete operator is squared, with its inner product, and how sites, links and spin frames enter its adjoint.
2. Derive its flat symbol and check that it lifts the doublers.
3. Derive its nonuniform links and on-site terms without consulting K.
4. Compare those terms with C_S and C_L on a curved test profile.

A forward site-to-link difference and its adjoint reproduce the flat Wilson Laplacian, but give no spin-curvature coefficient. If the substrate supplies no unique construction, the result is a family of conditional predictions. If it selects one with positive stiffness, the next test is a weak two-body force with the amplitude fixed by that choice.


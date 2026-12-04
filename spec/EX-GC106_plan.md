# EX-GC106 plan — the Whitney Hodge rule at small momentum and in the 4D counted sea

2026-12-04 | EXPLORATORY | Claude | Richard closed GC104 and GC105 and asked for both of Codex's follow-ups (17:13 UTC, "close 104 and 105. Can you do both 1 and 2.", on `review/EX-GC105_codex_review.md`). That message is the go-ahead. No cap was named, so the default exploratory cap of **2 core-h** applies, with an in-run stop at 1.8. Our construction; not LaViolette's Model G and not Chain Theory.

## Why

GC105 showed that the Whitney/Galerkin mass matrix W removes GC104's shear instability along [100]. Codex accepted this, with two limits:
1. W's "tensor speeds" of 4.3–4.8 are slopes fitted at L = 16 (q ≥ 0.39). The poles there sit at the pair threshold and carry little weight, so no wave was measured.
2. W was tested in the space-only sea only, where time is not counted. GC104 Part B showed that counting time like space fixes the axis by symmetry, but with the frozen rule it went unstable and anisotropic.

**Part A** measures W's tensor response directly at small q, including off-axis directions not tested before. **Part B** repeats GC104's Euclidean 4D sea with W.

## Method (common)

- Rule W as in GC105: the cubical Whitney mass matrix, exact for a cube-constant metric, M^W_IJ(C) = G^{ab}(g_C) Π_i w_i. Metric g = exp(ε c e), lapse 1, shift 0. Counted operator S = M^{1/2} d M^{−1/2}.
- **New Bloch engine** (`src/exgc106.py`). The flat W matrix is diagonal in momentum and cell type: M₀ = Π_{i∉I}(2 + cos p_i)/3. M^{±1/2} is expanded to second order in ε exactly, with the Sylvester (Daleckii–Krein) formulas for a diagonal M₀. R₁ = M₁/(r_a + r_b), R₂ = (M₂ − R₁R₁)/(r_a + r_b), and M^{−1/2} follows from them. The engine works in any D and at any (off-grid) external momentum q. The mass matrix is built in closed form, one factor per dimension.
- The flat W band is E² = Σ 4 sin²(p_i/2)/f(p_i) + m², so the projectors (Part A) and propagators (Part B) stay closed form. This was checked to 2e-14.

## Part A — W in the space-only sea at small q (Codex follow-up 1)

- Bloch sums on dense p grids (L_p = 64 and 48), at off-grid q = q n̂ with q ∈ {0.01, 0.02, 0.03, 0.04}.
- Directions [100], [110] and [111]; tensors e₊ and e×.
- m = 0.2 at L_p = 64 and 48; m = 0.5 at L_p = 48 only.
- For each q: Π(q) split into contact and pair parts, and the spectral weights g_r, Δ_r.
- K is fitted as Π_ren = Kq² + Qq⁴ over the four q values, with Π_ren = Π(q) − Π(0). κ(0) is the uniform inertia.
- **Pole tracking.** D_R(s) = Π_ren − 2Σ g_r s/(Δ_r(Δ_r² − s)), with s = ω². At each q the job records:
  - the real zero below the pair gap, its frequency ω(q) and residue Z = [−∂D_R/∂s]⁻¹;
  - its distance from the gap;
  - any imaginary-axis (growing) root.
- The direct speed is c(q) = ω(q)/q, extrapolated linearly in q² to q → 0.

## Part B — W in the Euclidean 4D sea (Codex follow-up 2)

This is GC104 Part B with F replaced by W, and everything else unchanged:
- Euclidean action W = −ln det(D_g + m) with D_g = S − S†, periodic L⁴ boxes with L = 12 and 16, and on-grid q = 2πj/L for j = 0–3. K and κ are fitted as Kq² + Qq⁴ over j = 1–3.
- The time direction uses the cubic-invariant shortcut (q along time, tensors E_xx, E_xx + E_yy, E_xy).
- The spatial runs are along [110] and [111]. [100] equals the time direction by t ↔ x symmetry, checked to 2e-15.
- [123] is dropped: its GC104 split was sensitive to the fit window.
- K_N^(4D) comes from the lapse family diag(−2, −2, −2, 2), static along x.
- m = 0.2 and 0.5.
- **The photon.** The flat massless W band has unit limiting speed in every direction (closed form above, checked in GC105 and here). It is reported, not scored.

## Scored predictions

| | Prediction | Role |
|---|---|---|
| S1 | **Sound.** (a) Rule F in the new engine reproduces GC105 Stage 1 (3D Bloch) and GC104 `respB2` (4D) to ≤ 1e-12. (b) Rule W reproduces GC105 Stage 2, the exact square-root block route at L = 16, for contact, pair and κ, to ≤ 1e-7. (c) The uniform W response matches a 5-point difference of the exact energy or action (exact M, exact square roots) to ≤ 1e-6, in D = 3 for + and × and in D = 4 for +, × and lapse. (d) Part A: K changes by ≤ 1e-3 relative from L_p = 48 → 64 (m = 0.2). (e) Part B: t ↔ x and the invariant shortcut hold to ≤ 1e-10, and the imaginary parts are ≤ 1e-12. | the machinery |
| A1 | **W is stable off-axis.** In the small-q limit, K₊₊ > 0 and K×× > 0 along [100], [110] and [111], at both masses. There is no growing root at any tested q. | the GC105 repair is not an axis accident (F was unstable along [110] too) |
| A2 | **The fitted slope is a real wave.** For every direction, tensor and mass there is a real pole below the gap at each q ≤ 0.04. c(q → 0) equals √(K/κ(0)) within 1%, and Z·κ(0) → 1 within 5%. | the low-frequency kernel has a simple propagating pole |
| A3 | **GC105's slopes are the long-wave speeds.** Along [100], c(q → 0) agrees with GC105's L = 16 values (4.77 / 4.27 at m = 0.2, 4.85 / 4.44 at m = 0.5, for + / ×) within 10%. | settles whether W's tensor waves really are about 4.5 c in the space-only sea |
| B1 | **Gate: W's 4D tensor sector has normal signs.** At L = 16, both masses, the time-direction tensor matrix κ_E (the q₀² coefficient on the [100] TT pair, equal to the [100] spatial one by symmetry) is positive definite. So are the spatial K matrices along [110] and [111]. | without this, B2 and B3 are not read |
| B2 | **Isotropy.** All generalised speeds (K against κ_E) along [110] and [111], both polarisations, are 1.00 ± 0.05 at L = 16 for both masses, and change by < 2% from L = 12 → 16. | time counted like space with a consistent Hodge rule gives light-speed tensor waves in every direction |
| B3 | **One G.** 2K₊₊/K_N^(4D) = 0.25 ± 0.025 along [100], both masses, L = 16. | the same Newton constant for potential and waves |

Priors:
- A1: no strong prior. The F rule failed along [110].
- A2: expected to pass; it is mainly a consistency check.
- A3: weak prior to pass.
- B1–B3: no prior. GC104 with F gave [111] speeds of 0.88 and 2K₊/K_N = 0.11.

**Reported, not scored:**
- the contact/pair split;
- the [111]/[100] and [110]/[100] speed ratios in Part A;
- the pole residues and gap distances;
- the fit-window sensitivity in Part B (j = 1 only against j = 1–3);
- the photon speed.

## Frozen interpretation

- **A1 fails.** W is not a full repair: the tensor sector is unstable off the axis. Report the direction and the term (contact or pair) that drives it.
- **A2 and A3 pass.** The space-only counted sea with a consistent Hodge rule has genuine tensor waves at about 4.5 c. Time must be counted (Part B).
- **A3 fails.** GC105's slopes were set by large-q terms. Report the direct speed.
- **B1 fails.** The 4D W sea has a wrong-sign tensor term (ghost or instability). Do not read B2 or B3.
- **B1 and B2 pass.** Counting time like space, with a consistent Hodge rule, gives isotropic light-speed tensor waves at O(q²) in the tested directions. Next steps: B3, then the gauge identity with lapse and shift, then a Lorentzian continuation.
- **B2 fails.** The anisotropy survives W. Isotropy needs a different complex or vertex.
- **B3 fails.** The potential and the waves have different G. Report the ratio.
- **S1 fails.** Fix before reading.

## Budget

Development timings (cloud, 1 core):
- Part A, one W evaluation (one q, one tensor): about 32 s at L_p = 64 and 14 s at L_p = 48. A job (5 q values) takes about 145 s and 60 s respectively. 18 jobs come to about 0.45 core-h.
- Part B at L = 16: a one-tensor evaluation takes about 24 s and a two-tensor one about 88 s; L = 12 takes about 0.32 times as long. 88 jobs come to about 0.65 core-h.
- Checks: about 0.01 core-h.
- Total about 1.1 core-h nominal. Parallel load has run up to 1.7× slower before (GC84, GC93), so it could reach the cap.
- **Cap 2 core-h** (the exploratory default), with an in-run stop at 1.8 core-h. The jobs run in priority order: Part A at m = 0.2, then Part B at L = 16, then Part A at m = 0.5, then Part B at L = 12. If the stop is hit, the missing pieces are reported unscored.

## Limits

- Part A is the space-only sea, with continuous time and lapse 1.
- Part B is Euclidean. A pass means equal O(q²) time and space stiffness of the induced action, not yet a Lorentzian propagator with positive spectral weight.
- Part B uses on-grid box momenta at L ≤ 16, as GC104 did, so its fit window reaches q ≈ 1.2. Window sensitivity is reported. Small-q 4D sums need larger grids than this cap allows.
- Lapse and shift are not included and the gauge identity is not tested. The reduced spectrum is not yet read as gravity (Codex).
- W is the lowest-order cubical Whitney family.

## Implementation notes (before production, 2026-12-04)

- **Code:** `src/exgc106.py`.
  - `Bgen`: the closed-form mass operator for both rules.
  - `pieces`: S₁ and S″ with a general diagonal M₀.
  - `respH`: Part A. `respE`: Part B, with the contact/pair split.
  - `pole`: the real zero, residue and growing root.
  - `jobA`/`jobB`, `run`, `checks`.
- **Checks already run (development)**, `results/EX-GC106/checks.json`:
  - (a) F against GC105 Stage 1: 4e-14. F 4D against GC104 respB2: 6e-15.
  - (b) W against GC105's exact block route: 7.3e-9.
  - (c) Uniform W against the exact energy or action: ≤ 7e-9.
  - t ↔ x: 2e-15. Invariant shortcut: 6e-15.
  - Flat W identity: 2e-14.
  - Builder: F equals GC104's `Bop` to 7e-16; W equals GC105's per-cube entry table to 9e-16.
- No physics results were looked at in development (timing runs only).

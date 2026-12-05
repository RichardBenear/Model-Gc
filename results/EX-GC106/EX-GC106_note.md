# EX-GC106 — the Whitney Hodge rule at small momentum and in the 4D counted sea (results)

2026-12-04 | EXPLORATORY | Claude | [Plan](../../spec/EX-GC106_plan.md), committed before production, with implementation notes. PI go-ahead 17:13 UTC ("close 104 and 105. Can you do both 1 and 2."), default cap 2 core-h. Used about 0.5 core-h: 0.45 production, plus checks, recompute and development. Cloud, Linux, Python 3.13, numpy 2.x. Our construction; not LaViolette's Model G and not Chain Theory. **PI CLOSED 2026-12-05 00:21 UTC.**

## Result in one paragraph

The Whitney (Galerkin) Hodge rule W gives a stable tensor sector in every tested direction, in both seas, but not GR's tensor sector.
- **Space-only sea (Part A, all pass).** The tensor waves are real propagating modes, measured directly at q ≤ 0.04. Each has a clean pole below the pair gap with residue Z·κ = 1.
- **They are fast and strongly anisotropic.** Speeds run from 4.8–4.9 c (+ along [100]) and 3.5–3.6 c along [111] down to 2.2–2.3 c (× along [110]). GC105's L = 16 slopes were right to 2%.
- **4D Euclidean sea, time counted like space (Part B).** The signs are now healthy: every temporal and spatial tensor stiffness is positive, where the frozen rule F had a negative ×. This is B1's pass.
- **Isotropy gets worse, not better.** Off-axis speeds are 0.55 and 0.89 along [110] and 0.75 along [111], against F's 0.95–0.99 and 0.88. B2 fails.
- **The one-G ratio is unchanged.** 2K₊₊/K_N^(4D) = 0.111, against GR's 0.25 and F's 0.112. B3 fails.
- So a consistent Hodge operator cures the instability. It does not cure the anisotropy. On this cubic complex the anisotropy is a property of the counted vacuum's O(q²) tensor response, not of the quadrature.

## Scores

| | Prediction | Measured | Verdict |
|---|---|---|---|
| S1 | (a) F engine = GC105 Stage 1 and GC104 respB2 ≤ 1e-12; (b) W = GC105 exact block route ≤ 1e-7; (c) uniform W = exact 5-point ≤ 1e-6 (D = 3, 4); (d) L_p 48 → 64 ≤ 1e-3; (e) t ↔ x, invariant shortcut ≤ 1e-10; imaginary parts ≤ 1e-12 | (a) 4e-14, 6e-15; (b) 7.3e-9; (c) 7.2e-9; (d) 3.4e-6; (e) 1.8e-15, 5.7e-15; imaginary 7e-17 | **pass** |
| A1 | W stable off-axis: K₊₊, K×× > 0 along [100], [110], [111], both masses; no growing root | all 18 K positive (smallest 0.031, × along [110] at m = 0.5); no growing root at any q | **pass** |
| A2 | Real pole below the gap at every q ≤ 0.04; c(q → 0) = √(K/κ(0)) within 1%; Z·κ(0) → 1 within 5% | all poles present; \|c/c_fit − 1\| ≤ 1e-5; Z·κ(0) = 1.0000–1.0001 | **pass** |
| A3 | [100] direct speed within 10% of GC105's L = 16 values | +1.2% to +1.9% (4.82 / 4.35 at m = 0.2, 4.92 / 4.52 at m = 0.5, for + / ×) | **pass** |
| B1 | Gate: κ_E (time) and K (space) positive definite on [100], [110], [111], both masses, L = 16 | all positive (smallest eigenvalue 0.032, × along [110]) | **pass** |
| B2 | Speeds along [110], [111] = 1.00 ± 0.05 at L = 16, L 12 → 16 change < 2% | [110] 0.549–0.559 (×) and 0.891 (+); [111] 0.746–0.748; [110] × changes 2.4% | **fail** |
| B3 | 2K₊₊/K_N^(4D) = 0.25 ± 0.025 along [100] | 0.112 (m = 0.2), 0.111 (m = 0.5) | **fail** |

## Part A — space-only sea, small q (L_p = 64 for m = 0.2, L_p = 48 for m = 0.5)

| m | direction, tensor | K | contact | pair | κ(0) | c (direct) |
|---|---|---|---|---|---|---|
| 0.2 | [100] + | 0.4085 | 0.3226 | 0.0859 | 0.01755 | 4.825 |
| 0.2 | [100] × | 0.1212 | 0.1198 | 0.0014 | 0.00642 | 4.346 |
| 0.2 | [110] + | 0.2802 | 0.2225 | 0.0577 | 0.01477 | 4.356 |
| 0.2 | [110] × | 0.0318 | 0.0468 | −0.0150 | 0.00642 | 2.225 |
| 0.2 | [111] +, × | 0.1270 | 0.1110 | 0.0160 | 0.01013 | 3.541 |
| 0.5 | [100] + / × | 0.4052 / 0.1196 | | | 0.01675 / 0.00585 | 4.919 / 4.523 |
| 0.5 | [110] + / × | 0.2779 / 0.0310 | | | 0.01402 / 0.00585 | 4.452 / 2.301 |
| 0.5 | [111] +, × | 0.1257 | | | 0.00948 | 3.642 |

- **The waves are real.** At q = 0.01–0.04 the pole sits at 2–48% of the pair gap. Its speed changes by at most 0.3% across q, and the residue tends to 1/κ(0). The flat kernel is a simple propagating pole, so the GC105 slopes describe genuine waves.
- **The anisotropy is large.** Speeds run from 2.2 to 4.9 c, a factor of 2.2. The ratio of stiffness to inertia depends on both direction and polarisation.
- The [111] polarisations are equal, as the three-fold symmetry requires. The × along [110] is the softest mode; its pair term is negative, but the contact term keeps it positive.
- The direct speed agrees with a separate quadratic-in-q² refit of ω²/q² to 1e-5 (recompute).

## Part B — Euclidean 4D sea with W (L = 16; L = 12 in brackets)

| m | direction | speeds | K eigenvalues | κ_E eigenvalues | 2K/K_N (+, ×) |
|---|---|---|---|---|---|
| 0.2 | [100] | 1, 1 (by t ↔ x) | 0.108, 0.324 | 0.108, 0.324 | 0.112, 0.037 |
| 0.2 | [110] | 0.559 (0.573), 0.891 (0.882) | 0.034, 0.215 | 0.108, 0.270 | |
| 0.2 | [111] | 0.748 (0.749), equal pols | 0.101 | 0.180 | |
| 0.5 | [100] | 1, 1 | 0.105, 0.319 | 0.105, 0.319 | 0.111, 0.037 |
| 0.5 | [110] | 0.549 (0.563), 0.891 (0.881) | 0.032, 0.211 | 0.105, 0.266 | |
| 0.5 | [111] | 0.746 (0.747) | 0.098 | 0.176 | |

K_N^(4D) = 5.80 (m = 0.2) and 5.74 (m = 0.5).

- **The signs are fixed.** With F, the × along [100] had K = κ = −0.012 in 4D. With W, every eigenvalue is positive, so B1 passes.
- **On the axis the two polarisations differ threefold in stiffness** (0.32 against 0.11). Their speed is still exactly 1, but only because t ↔ x makes K and κ_E equal.
- **The off-axis speeds are below 1 and differ between polarisations.** For comparison, F gave 0.88 along [111] and 0.95–0.99 along [110] (GC104).
- **Fit window.** The j = 1 alone readings differ from the j = 1–3 fit by ≤ 0.009, so the anisotropy is not a large-q artefact.
- **B3.** The + ratio, 0.111, equals F's 0.112. The × ratio is 0.037.
- **The photon.** The flat W band is E² = Σ 4 sin²(p_i/2)/f(p_i) + m², with unit limiting speed in every direction, so light stays isotropic while the tensors do not.

## What it means

- **Instability and anisotropy are separate problems.** GC104's instability came from the Hodge quadrature, and W removes it everywhere tested (A1, B1). The anisotropy does not come from the quadrature: W makes it worse in 4D. It belongs to the counted DK vacuum on a cubic complex.
  - Hypercubic symmetry fixes rank-2 responses. The O(q²) tensor response is rank 4 and admits non-Lorentz invariants such as Σ_μ q_μ² h_μν h_μν. Both Hodge rules generate them.
- **Counting time like space helps but does not finish the job.** It brings speeds from 2–5 c down to 0.55–1, which is the right order, but not to 1 off the axis.
- **One G fails the same way under both rules.** The + ratio is 0.11 with F and with W, so it is set by the sea, not the quadrature.
- **For the mechanism goal:** a counted vacuum on a regular cubic lattice induces Newtonian N correctly (GC85–GC96), but not an isotropic, single-G tensor sector at O(q²). Whether that is lattice diffeomorphism breaking showing up in the tensor channel is untested. The gauge identity with lapse and shift (Codex) would show it: pure-gauge perturbations h = ∂ξ should give no response, and any residual measures the breaking.

## Possible next steps (not planned)

- **Gauge (Ward) identity.** Compute the response to pure-gauge h_μν = ∂_μξ_ν + ∂_νξ_μ (lattice-differenced) in the 4D W sea. A nonzero O(q²) residual would mean the anisotropic invariants are diffeomorphism breaking, which a counterterm or a different complex must remove.
- **A complex with more symmetry**, for example a random or simplicial complex averaged over orientations, to test whether the anisotropy is specific to the cubic lattice.

## Files

- `src/exgc106.py` (engine; `checks` → `checks.json`, `run` → `records/`, `run.log`).
- `src/exgc106_score.py` → `EX-GC106_results.json`.
- `src/exgc106_recompute.py` → `EX-GC106_recompute.json`. Exact real-space W at L = 4 (D = 4 along [111] ×, D = 4 along [100] +, D = 3 along [110] ×), against the Bloch engine: ≤ 6.5e-7, at the level of the 5-point difference error. It also refits the Part A speeds separately.

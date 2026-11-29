# EX-GC72 — does λ* head to 4 as packet stress shrinks?

2026-11-29 | EXPLORATORY | Claude | **Plan only; not run.** Written at the PI's request (2026-11-29 14:01 UTC, "yes" to "write the plan for 3 with 2 folded in"). This is option 3 of the bound-body discussion, which is Codex's EX-GC71 review priority 3, with priority 2 folded in. The run waits for the PI's go-ahead. **Requested cap: 2.5 core-h** (expected about 2.4; the default 2 core-h would need raising). Our construction; not LaViolette's Model G and not Chain Theory.

## Why

71 showed that the pair calibration λ* changes with packet mass at fixed width, and that packet size does not explain it. The Codex review (`review/EX-GC71_codex_review.md`) accepted that but not the claim that stress is the cause. Its reasons:
- the "GR target" was 69's empirical relation, not a solved force;
- mass also changes velocity;
- the light-mass crossing was extrapolated far beyond its two λ points.

A clean way forward is to make the packets nearly stress-free (dust-like), where R = 1 is the right GR target without any derivation, and see where λ* goes.

### What the existing records already say

This was computed while writing the plan, from committed records only. Normalising R by each packet's measured centre-of-energy velocity v_E (Codex's suggestion) instead of nominal V = 0.2, the four base-geometry λ* values lie on a straight line in the rest stress fraction Π = Σq/E − 1:

| m (σ = 5) | Π | v_E | λ* (v_E-normalised) | λ* (nominal) |
|---|---|---|---|---|
| 0.45 | 0.214 | 0.171 | 4.392 | 4.646 |
| 0.6 | 0.1355 | 0.179 | 4.130 | 4.277 |
| 0.8 | 0.082 | 0.185 | 3.961 | 4.055 |
| 1.0 | 0.055 | 0.187 | 3.875 | 3.945 |

- **Fits.** v_E-normalised: λ* = 3.695 + 3.25 Π, residuals ≤ 0.005. Nominal: λ* = 3.695 + 4.40 Π, residuals ≤ 0.015.
- **Both give the same dust intercept, 3.695.** If the line holds to Π → 0, nearly stress-free packets need λ ≈ 3.7, not 4.
- **The fine geometry sits slightly higher.** The m = 0.4 packet (Π = 0.137, from 68) is 0.056 above the v_E line (0.019 above the nominal line).

So the data-driven expectation is not λ* → 4. This study tests it against the alternative that the line bends towards 4 at low stress.

## Hypotheses

- **H_lin.** λ* is linear in Π down to dust. In the fine geometry it is the base line shifted by the fine anchor's offset.
- **H_4.** λ* → 4 as Π → 0 (GR's dust value with no lattice offset), so the line bends.

## Setup (frozen)

- **Rule and estimator.** PN2 (source N_xN_{x+a} P, coupling −β·P), κ₀/2 with κ normalised by each mass's own rest charge, V = 0.2 nominal preparation, 67's `run_pair` and F₁ estimator (full window).
- **Fine geometry** (67/68's 1.5× larger setup, which controls overlap and boundaries at larger width): n = 73, σ = 7.5, separation 21, T = 12, dt = 0.1. Low-stress packets: m = 0.8 (Π = 0.039) and m = 1.2 (Π = 0.018), measured by a code test while writing this plan.
- **Base geometry** for the brackets: as in 71.
- **Primary normalisation:** R_E = F₁(V)/F₁(0)/√(1 − v_E²), with v_E the moving packet's flat-N centre-of-energy velocity at t = 0. R_nom (nominal V) is reported alongside.
- Code: `src/exgc72.py`.

## Parts

- **72A, low stress (fine geometry).**
  - m = 1.2: rest, λ = 4, λ = 3.7 (brackets both hypotheses).
  - m = 0.8: rest, λ = 4. Its λ* uses the slope interpolated in Π between fine m = 0.4 (68) and fine m = 1.2. This is a reading, not a gate.
- **72B, brackets** (Codex priority 2, base geometry, reusing 71's rests): m = 0.45 at λ = 4.7, and m = 1.0 at λ = 3.9.
- **72C, time step** (Codex: recheck the heavy packet's sign): m = 1.0 rest and λ = 4 at dt = 0.05.
- **Statics:** v_E, Π, λ*_GR (71's source-balance value, reported only) and the rest-pair midpoint depth for each packet.

## Predictions (written before any run)

| | Quantity | Prediction | H_4 would give |
|---|---|---|---|
| P1 | fine m = 1.2: λ*_E (own slope, 4 and 3.7) | 3.81 ± 0.06 | ≳ 3.95 |
| P2 | base m = 0.45, λ = 4.7: R_nom | 0.99880 ± 0.0010 (71's two-point line, extended) | — |
| P3 | base m = 1.0, λ = 3.9: R_nom | 1.00166 ± 0.0010 | — |
| P4 | base m = 1.0, λ = 4, dt = 0.05: R_nom | 0.99800 ± 0.0010 (stays below 1) | — |

- **P1 basis:** the v_E line 3.695 + 3.25 Π at Π = 0.018, plus the fine-anchor offset (+0.056), gives 3.809. Under the nominal normalisation the same construction gives 3.79, reported as a reading.
- **P2 and P3** test curvature in λ (71's light crossing was extrapolated 0.39 beyond its data). A pass means the two-point slopes and crossings stand.

Readings:
- **Fine m = 0.8:** λ*_E against H_lin's 3.88.
- **Dust intercept in the fine geometry.** A line through fine m = 0.4, 0.8 and 1.2 at Π → 0, against 4.00 (H_4) and about 3.75 (H_lin).
- **λ-slope against Π.** Base slopes run −0.0221, −0.0281, −0.0331, −0.0365; a fine m = 1.2 slope near −0.039 would continue the trend.

## Checks

- **C1.** Each fine rest pair's midpoint depth equals the fine m = 0.4 value to 2%.
- **C2.** v_E is reported for every packet; R_E and R_nom use the same F₁.
- **C3.** 72B's runs reuse 71's rests, and those runs reproduce 71's setup exactly: the initial kappa matches to 1e-12.

## Recompute

F₁ by explicit design matrix (full and t ≥ 2) for every R, slope and λ*, in both normalisations. v_E by a second path: the energy-weighted mean of the group velocity over the packet's momentum distribution with the lattice dispersion. Shared: builders, evolve, `run_pair`.

## Budget

From 68's wall times on this container (two runs in parallel):
- 5 fine runs × about 1450 s = 7250 s;
- 2 base runs × about 215 s = 430 s;
- 2 base runs at half time step × about 430 s = 860 s.

Total about 8540 s (2.37 core-h). **Cap requested: 2.5 core-h.** If the PI prefers to stay at 2: drop 72C (−0.24) and fine m = 0.8 rest (use the λ = 4 run against fine m = 0.4's rest scaled by charge; −0.40). That fallback is not registered unless chosen.

## Not done (noted for the review)

- Codex's priority 1, an independent linearized-GR pair-force calculation.
- Packet width and stress traces during the fit; run_pair records only momentum histories.
- A volume variation of the heavy-packet sign beyond the fine geometry.

# EX-GC65 — two diagnostics before the mechanism step: the in-plane spin miss, and well depth against box size

2026-11-28 | EXPLORATORY | Claude | PI go-ahead 2026-11-28 19:57 UTC ("do 65, but let's not forget to look for the mechanism at some point"). Cap 2 core-h (expected about 1.7); raised to 2.2 core-h by the PI at 20:13 UTC after the first n = 65 runs projected about 2.05. Responds to `review/EX-GC64_codex_review.md`, priorities 1 and 2. Our construction; not LaViolette's Model G and not Chain Theory.

## Why

EX-GC64 left two results that the review asked to explain before anything else changes.

1. **The in-plane spin miss.** The hybrid source (counted orbital current + 58's ¼Cᵀs) has 0.9930 of the PS dipole. 59's probe reads 0.9918 and 0.9923 on axis but 0.9857 in the plane at d = 16 (both halves of the time window, per the review). In the plane, the probe's raw spin Σ responds to the shear of β as well as its rotation (59/60: shear coefficient 0.093 for Σ, 0.002 for J). The hybrid changes the near-field orbital current, which can change the shear at the probe by more than the dipole.
2. **Depth.** With λ = 4, the momentum rule's own R moved from 1.0031 (κ₀/2) to 0.9986 (κ₀) to 0.9897 (2κ₀) in the 49³ box. If this is a higher-order (κ²) gravity effect, it survives a larger box. If it is the box, it shrinks. λ* = 3.91 is the target the λ question aims at, so it must be known whether that number belongs to the physics or to the box.

The mechanism step (a rule that tallies directed coincidences and measures their energy exchange, EX-GC66) is next once these are settled. It is not part of this study.

## 65A: the in-plane spin miss

Static zero-box fields from 59's pipeline for PS and for the hybrid H, both source spins.
- Sites: plane d = 16 and axis d = 16 in n = 97 (as 64), and plane d = 24 in n = 129.
- **Prediction step, before any probe is evolved.** For each site and source, compute 61's probe-density-weighted gradient matrix M (`exgc61.wgrad`, the source-odd field ½(B_up − B_down)). The frozen 60 coefficients (`exgc61.K60`) then give predicted Σ and J rates.
- **Measurement.** 61's probe (`exgc61.Probe`, same Hamiltonian as 59's PS probe) in each static field, recording Σ, L and J. Odd rates come from `exgc61.odd_rate`.

| | Prediction | Basis |
|---|---|---|
| P1 | measured (H/PS) Σ ratio within 0.002 of the frozen two-coefficient prediction, at all three sites | 60/61 calibration predicted new sites to 0.02–0.5% |
| P2 | J ratio H/PS within 0.003 of the dipole ratio 0.9930, at plane 16 and plane 24 | J is nearly shear-blind (0.002) |
| P3 | Σ ratio at plane 24 closer to 0.9930 than at plane 16 | the near-field difference falls faster than the dipole |

If P1 and P2 hold, the 64 plane miss is the Σ detector's shear response, not the source.

## 65B: depth against box

The momentum rule P and the counted rule D2-E1 (frozen, 63/64), at κ₀/2 and 2κ₀, σ = 5, separation 14, V = 0.2, T = 8, dt = 0.1, full fit window, in boxes n = 49 (from 64) and n = 65 (new). Each rule gets its **own** rest control (V = 0 of the same rule, depth and box). New runs:
- n = 49: D2-E1 rest at κ₀/2 and 2κ₀;
- n = 65: P and D2-E1 at V = 0 and V = 0.2, at κ₀/2 and 2κ₀.

| | Prediction | Basis |
|---|---|---|
| P4 | ΔR = R(D2-E1) − R(P) at n = 65 within 0.002 of its n = 49 value at each depth | 64: offset portable |
| P5 | own-rest R(D2-E1) within 0.001 of the shared-rest value at each depth (n = 49) | 64 C2: rest forces equal to 5e-5 at base |

Reported without a gate, because I cannot predict which reading holds: the depth slope of R(P), D = R(P, 2κ₀) − R(P, κ₀/2), at n = 49 (−0.0134) and n = 65.
- If |D| changes by less than 20%: a depth (κ²) effect.
- If it falls by more than half: mainly the box.
- In between: mixed.

## Checks

- **C1.** 65A at axis 16 with PS reproduces 64's PS rate to 1e-10 (same field, same probe Hamiltonian).
- **C2.** Source reversal flips every odd rate (even part / odd part < 1e-6).
- **C3.** The n = 49 runs reused from 64 are byte-identical files (hash recorded).

## Recompute

- Odd rates by an independent lstsq on the saved angle histories.
- F₁ by an explicit design matrix, full window and t ≥ 2.
- The gradient prediction recomputed from the saved M matrices with K60 written out.
- Shared: records, field builders, probe Hamiltonian, evolve.

## Budget

- n = 65, T = 8 runs: about (65/49)³ ≈ 2.3 times 64's (P about 550 s and D2-E1 about 650 s per V, pair + single). That is 8 runs, about 4800 s.
- n = 49 rests: about 560 s.
- 65A: 12 probe runs plus 8 static solves (two at n = 129), about 800 s.

Total about 6200 s (1.7 core-h). I time the first runs and stop to ask if the projection passes 2 core-h.

# EX-GC127 Stage 2b note — gate G0 failed; the cause is the coarse transverse grid, which also explains Stage 2

2026-12-08 | EXPLORATORY | Claude | [Plan](../../../spec/EX-GC127_stage2b_plan.md) (committed before production) | PI go-ahead 22:23 UTC, default cap 2 core-h. Used **0.28 core-h** in phase 1, plus 0.08 core-h of post-gate diagnosis (development). PI CLOSED 2026-12-08 23:19 UTC ("I sign off on gc127"). CVM, our construction.

## Result first

- **G0 failed, so the study is unresolved and phase 2 did not run, as the plan requires.** The tensor wave's LNO cost at A = 0.05 came out negative (−2.13e-9 per site), at q = 0.49μ, where the vacuum's tensor stiffness is known to be positive.
- **The diagnosis, run after the gate:** the balanced (PV-cancelled) stiffness is a tiny difference of large per-flavour stiffnesses. A uniform 12-point momentum grid cannot resolve it, and it gets even the **sign** wrong. With the linear engine at the same q, spectrum C, μ = 0.2:

| Grid | Balanced TT stiffness per q̂² |
|---|---|
| uniform, 12 points (as in the planar engine) | **−5.18e-4** |
| mapped (a = 0.9), 12 points | +9.90e-5 |
| mapped (a = 0.9), 20 points | +9.52e-5 |

- **This also corrects the Stage 2 explanation.** I blamed Stage 2's failure on the Hodge vacuum's wrong-sign Weyl² term (tensor stiffness turning over near 1μ). That was wrong: a ghost below threshold makes the Euclidean kernel larger, not negative. The real cause is the same coarse uniform transverse grid. An addendum has been added to the Stage 2 note.

## Fix

Use the mapped grid (a = 0.9, the GC108–126 practice) in the three Bloch directions of the planar engine. Momenta become u − a sin u with weights Π(1 − a cos u); the k ↔ −k pairing is kept. Also add a gate on the yardstick's size: at A = 0.05 the planar tensor cost per A² must match the linear engine's mapped-grid stiffness (+9.5e-5 per q̂²) within 5%. This is proposed as Stage 2c and needs the PI's go-ahead.

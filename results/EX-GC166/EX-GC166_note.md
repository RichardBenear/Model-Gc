# EX-GC166 — the trapped-fermion bag with heavier regulators and exact walls (EXPLORATORY)

2026-12-22 · Claude · plan `spec/EX-GC166_plan.md` (+ pre-run addendum) · ~0.45 cloud core-h of 1 · Our construction.
Follow-up of EX-GC165. PI CLOSED 2026-12-22 (02:56 UTC, "close 164, 165, 166").

## Result in one paragraph
The 16-site ring keeps its bag: eight fermions trapped in a region of reversed twist bind by **3.8%** below eight free
fermions even when the wall energy is computed exactly from the full fermion determinant (3.85% in the independent
recomputation) and the regulators are heavier than every ring mode. The exact wall is cheaper than the gradient
expansion said (64-86% of it on the 16-site ring), so binding got slightly stronger (gradient expansion 2.8%). One,
two or four fermions still do not bind. But the shorter rings (4 and 8 sites) fail for a new reason: with heavy
regulators their vacuum no longer picks the twist pi. It picks twist 0, which leaves a massless fermion, so the
"reversed region" there is not a bag but the decay of a false vacuum (energy runs off to minus infinity with size).
So EX-GC164's "the vacuum always picks the mass-giving twist" holds only when the ring is long compared with the
regulator length (here n = 16, M n ~ 19-29).

## Scores (frozen, not re-scored)
| item | result |
|---|---|
| H1 Z(pi) > 0, n 4/8/16 | **PASS** (1.07e-4, 2.32e-5, 6.57e-6 per ring site) |
| H2 exact tension below gradient expansion, all 84 entries w <= 3 | **PASS** (ratio 0.64-0.999) |
| H3 N = 8 binds on >= 2 of 3 rings | **PASS on the registered wording, but only 1 genuine bag** (n 16). n 4 and 8 "bind" by running away (false vacuum, see below); the registration did not foresee this. Read as: the forecast's intent fails. |
| H4 exact binding >= gradient-expansion binding | **PASS** (all cases; n 16 N 8: 3.78% vs 2.82%) |
| H5 bound optima have R >= 3 and R >= 2w | PASS on wording; n 4/8 optima sit at the R grid edge (80) = runaway |
| G1 determinant vs closed-form V | PASS (4.6e-8, 1.7e-6) |
| G2 gentle wall exact vs gradient expansion (2%) | PASS (5.8e-5, 4.1e-4) |
| G3 two blocks equal | PASS (1.1e-13) |
| G4 box 160 vs 224 | PASS (1.2e-4) |
| G5 transverse order 32 vs 48 | PASS (1.3e-7) |
| G6 level, finite differences vs shooting | PASS (8.9e-4) |

## The n = 16 bag (exact walls)
N = 8: E / (8 m_inf) = 0.9622 (recompute with a fresh determinant at the exact optimum and the shooting solver:
0.9615). R = 24.5 lattice units (R m_inf = 2.4), interior twist 0.25 pi, wall width w = 6 = **the largest table value**
(the optimum wants a softer wall; binding may be a little larger). N = 1, 2, 4: ratio 0.99996-0.99998 (unbound by the
1e-3 criterion). Gradient expansion: N = 8 0.9718 (R 29, twist 0.5 pi).

## The vacuum flip on short rings (diagnostic, not forecast)
V(0) - V(pi) per ring site: n 4 -4.4e-5, n 8 -1.9e-6, n 16 +9.4e-8; V''(pi) is negative for n 4 and 8 (pi is a local
maximum). With the regulators (1.2-1.5-1.8) heavier than the ring modes (<= 1), their large signed weights dominate the
twist energy on short rings; on the 16-site ring they are suppressed and the light field's preference for pi wins.
In EX-GC165 (lighter regulators, t = 1) pi was the vacuum for all rings but the stiffness was negative on short
rings. Either way, short rings are not a clean setting.

## Deviations
- The plan's Chebyshev interpolation in transverse momentum was replaced before production by an exact reduction
  (D^dag D + S_perp), committed in the pre-run addendum; G3/G5 redefined there.
- The first Stage C run crashed (ARPACK non-convergence when the optimizer chased the runaway to huge R; ~0.17
  core-h). Fix after the crash, before any bag result was read except the n = 4 runaway lines: skip refinement for
  runaway optima, keep R inside the scanned range, fall back to shooting if ARPACK fails (no fallbacks occurred).
- Not checked before registering: whether pi stays the vacuum with set B. It did not on n 4 and 8.

## Limits
Thin-wall planar tension for a wall that is not thin (R/w ~ 4); continuum radial Dirac level; spherical symmetry;
w capped at 6; one regulator set; light-field's other ring modes not trapped by construction; no dynamics, no
inertia or gravity test yet.

## Files
`src/exgc166.py` (engine), `src/exgc166_stage.py` (A: Z, V; B: exact slabs, G1-G5), `src/exgc166_bag.py` (C, G6),
`src/exgc166_score.py` (scores + recomputation). Records `exgc166_{A,B,C,score}.json`. Platform: Linux cloud,
Python 3.13, numpy 2.x.

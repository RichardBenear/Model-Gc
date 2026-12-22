# EX-GC168 — ring-length window of the trapped-fermion bag (EXPLORATORY)

2026-12-22 · Claude · plan `spec/EX-GC168_plan.md` · ~0.64 cloud core-h (default cap 2, own stop 1) · Our construction.
Follow-up of EX-GC167. PI CLOSED 2026-12-22 (18:10 UTC, "go ahead and close 168").

## Result in one paragraph
**The bag is not a one-ring accident, but it lives in a narrow band of ring lengths, and binding falls steeply with
ring length.** Eight trapped fermions bind by **20% on the 12-site ring, 7.1% on 14 and 1.8% on 16**, and not at all
on 18, 20 or 24. The twist pi is the true vacuum on every ring tested here (12-20). Below the band, GC166 found the
wrong vacuum at 4 and 8 sites (10 not tested), so the band is about 12 to 16 sites. It is bounded below by the
vacuum flip and above by the loss of binding. All forecasts that could be tested passed. A planned check with more
fermions (12 and 16) was **invalid as designed**: it put them all in the lowest level, which holds only 8 (Pauli).
Those runs are kept, but they are not results.

## Numbers (8 fermions, free spherical profile, GC167 method)
| ring n | vacuum pi? | B at rho = 1 (gradient expansion) | rho_pl (exact slab) | **B at rho_pl x 0.968** | centre twist | half radius |
|---|---|---:|---:|---:|---:|---:|
| 12 | yes | 18.6% | 0.893 | **20.2%** | 0.03 pi | 25.4 |
| 14 | yes | 5.8% | 0.863 | **7.1%** | 0.10 pi | 21.6 |
| 16 | yes (GC167) | 1.1% | 0.897 | **1.8% +- 0.3%** (GC167) | 0.32 pi | 23.8 |
| 18 | yes | none | — | none (no bound shape at rho 0.868 either) | | |
| 20 | yes | none | — | none | | |
| 24 | yes (GC167) | none | — | none (GC167) | | |
On the 12-site ring the centre twist goes almost all the way to 0 (0.09 rad, close to the table edge pi/64), so the
inside is nearly the fully reversed vacuum. On the 12-site ring 4 fermions also bind (8.7%). Splitting 8 into 4 + 4
costs energy on every bound ring.

## Scores (frozen, not re-scored)
| item | result |
|---|---|
| F0 pi is the vacuum on 12, 14, 18, 20 | **PASS** (V(0) - V(pi) > 0, V''(pi) > 0, Z(pi) > 0, minimum at pi on all four) |
| F1 main: binds on 12 and 14, not on 18 and 20 | **PASS** (20.2%, 7.1%; 18 and 20 no bound state) |
| F2 binding falls with n | **PASS** (20.2 > 7.1 > 1.8) |
| F3 rho_pl in 0.85-0.95 | **PASS** (0.893, 0.863) |
| F4 N = 12, 16 on long rings | **NOT TESTED**: design error, Pauli (see Deviations) |
| F5 E(8) < 2 E(4) | **PASS** (n 12: 6.39 vs 7.30 m_inf; n 14: 7.45 vs 8.00) |
| G1 n = 16 rerun reproduces GC167 | PASS (3e-10, 1.3e-9) |
| G2 level: finite differences vs shooting, 1e-3 | **FAIL** narrowly (1.17e-3, 1.25e-3; effect on B ~0.1%) |
| G3 | reported only (same code as the tables) |

Separate recomputation (`src/exgc168_recompute.py`: different spline, Simpson, shooting level): B = 20.25% (n 12) and
7.24% (n 14), vs 20.18% and 7.14% in the engine.

## Deviations
- **F4 design error.** The level holds 8 fermions (2 spin x 4 tastes, GC165). Placing 12 or 16 in it breaks Pauli.
  Their numbers (for example n 20, N 16 "binds 8.6%") are in `exgc168_search_n*.json` but are not results. A correct
  test needs the next levels (kappa = +1 and the second kappa = -1 level), which the solver does not compute yet. The
  n = 24 N > 8 runs in the plan were not run.
- The n = 14 rho 0.868 search stopped at its iteration limit (400). The exact-slab re-optimization started from it,
  so 7.1% may be slightly low.
- The n = 18 rho 0.868 search ended at a local minimum above the vacuum (ratio 1.005). The vacuum (ratio 1) is
  lower, so it is unbound either way.

## Limits
As GC167, plus: curvature factor 0.968 from the 16-site ring applied to every ring (not recomputed); the profile
clamp at pi/64 is nearly active on the 12-site ring; 10 sites not tested; one regulator set and hop t = 0.5 (the band
in n may move with them, since the flip at short rings comes from the regulators).

## What it means
The bag is real in this model over a band of internal ring lengths, and it is strongest just above the point where
the regulators flip the vacuum. Its binding is very sensitive to ring length (factor ~10 from 12 to 16 sites). So
the ring length acts like a coupling constant that must be chosen. It is not predicted.

## Files
`src/exgc168.py` (A: tables and vacuum checks; S: searches; X: exact slab), `src/exgc168_recompute.py`,
`src/exgc168_score.py`; records `exgc168_{tables,search,slab}_n*.json`, `exgc168_recompute.json`, `exgc168_score.json`.
Platform: Linux cloud, Python 3.13.18, numpy 2.5.3, scipy 1.18.1.

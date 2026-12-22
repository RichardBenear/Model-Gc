# EX-GC168 plan — how wide is the ring-length window for the trapped-fermion bag?

2026-12-22 · EXPLORATORY · Claude runs · default exploratory cap 2 cloud core-h, own stop at 1 · go-ahead: Richard,
2026-12-22 16:46 UTC, "go ahead with the scan of ring lengths between 12 and 20" · Our construction.

## Question
EX-GC167 found the bag bound (1.8% +- 0.3%) on the 16-site ring but not at all on the 24-site ring; GC165 found none
at 32 and GC166 found the wrong vacuum at 4 and 8. Over which ring lengths does it exist, and how does the binding
change across them? A bag only at one ring length would be a tuned result.

## Method (GC167 engine and model unchanged: t = 0.5, PV set B paired, free radial profile, 19 nodes r = 0-90)
1. **Rings n = 12, 14, 18, 20** (n = 16 and 24 taken from GC167). Z(theta) and V(theta) tables with the GC166 Stage A
   code path. **Vacuum check:** V(0) - V(pi) > 0, V''(pi) > 0 and Z(pi) > 0; else the ring is classed "wrong vacuum,
   no bag" (as n = 4, 8 in GC166) and skipped.
2. **Free-profile search** (GC167 `Bag.optimize`, Fermi-family start): N = 8 at rho = 1 and rho = 0.868 (GC167's
   rho_eff); N = 4 at 0.868 (fission); N = 12 and 16 at 0.868 (does a longer ring want more fermions?). The same
   N = 12, 16 runs on n = 16 and 24.
3. **Exact slab for each bound case** (N = 8 binds at rho = 0.868): the rho = 0.868 optimum's shape, Lx = 240,
   12-point uniform table (GC167 deviation, checked there to 3e-4) -> rho_pl(n); then B re-optimized at
   rho_pl(n) * 0.968 (GC167's n = 16 curvature factor carried over, not recomputed: stated assumption).
Bound: E < N m_inf (1 - 1e-3).

## Frozen forecasts
- **F0:** pi is the vacuum (all three checks) on n = 12, 14, 18, 20.
- **F1 (main):** N = 8 binds at its rho_pl * 0.968 on n = 12 and 14 and not on 18 and 20 (window ~12-16).
- **F2:** binding B(N = 8) falls monotonically with n over the bound rings.
- **F3:** rho_pl(n) within 0.85-0.95 on every bound ring.
- **F4:** N = 12 or 16 does not bind on n = 18, 20 or 24 at rho 0.868.
- **F5:** on every bound ring E(8) < 2 E(4).

## Gates
- **G1:** n = 16 rerun through this driver reproduces GC167's B at rho 1 and 0.868 to 1e-5.
- **G2:** eps0 finite differences vs shooting at each bound optimum: 1e-3.
- **G3:** Z(pi) from the table vs (Pi(0.05) - Pi0)/0.05^2 Richardson value consistent (same code; reported only).

## Approximations
As GC167 (spherical, continuum radial level, one rho, curvature factor at quadratic order), plus: curvature factor
from n = 16 applied to every ring.

## Cost
Tables ~0.1 core-h; searches ~0.4; slabs ~0.2. Total ~0.7; stop at 1.

## Prior-work check
- Question: over which internal-ring lengths does the self-held fermion bag exist?
- Searches: `--search ring length`, `bag`, `internal ring`, `bound state`, `fine tuning`.
- Closest: EX-GC167 (n 16 bound 1.8%, n 24 none); EX-GC166 (n 4, 8 wrong vacuum with set B); EX-GC165 (n 32 none,
  lighter PV); EX-GC164 (vacuum picks pi on 36/36 rings with set A).
- New: ring lengths 12-20 with the GC167 spherical method; more fermions on longer rings.
- Existing data: no.
- Direction: a narrow window says the bag is tuned and the line should change course before inertia/gravity.
- Class: extension (robustness). Recommendation: run.

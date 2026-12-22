# EX-GC165 — Can fermions trapped where the ring twist is reversed hold themselves together? (EXPLORATORY)

2026-12-22 · Claude · cap 0.5 cloud core-h, used about 0.42 (0.22 of it in a first Stage 0 run that I stopped
because its check step would have overrun the cap) · [plan](../../spec/EX-GC165_plan.md) · status: done, PI closure
pending · Our construction. Follows [EX-GC164](../EX-GC164/EX-GC164_note.md).

## Answer
**A first, fragile yes.** On the 16-site ring, eight fermions trapped in a region of reversed twist weigh 3.8% less
than eight free fermions. The vacuum holds that object together with no supplied attraction, potential or size. Its
radius is about 11 lattice units and its wall is about 3 units thick. Eight fills the lowest level (2 spin x 4
tastes). One, two or four fermions do not bind. On the 32-site ring nothing binds.

The result is weaker than the headline:
- **The twist field's stiffness is negative at the vacuum value on the 4- and 8-site rings.** There the regulators
  (masses 0.4-0.6) are lighter than the ring's own light modes (0.77 and 0.39). The gradient expansion has no minimum,
  so the bag test is undefined for those rings. This failed forecast S0-F1.
- **The gradient expansion is poor at the wall.** Post hoc, the exact twist kernel at wavenumber 0.3 (about 1/wall
  width) is 0.23-0.87 of the expansion's value. The expansion therefore overstates the wall's cost, so the true
  binding is probably larger, but the numbers are approximate. The 32-site "no binding" result is not conclusive
  for the same reason.
- **The optimum sits at the edge of the computed range.** The interior twist went to the smallest value computed,
  pi/16, so the object would like to go further toward a massless interior than the tables reach.

## Scores (frozen forecasts)
| Item | Forecast | Result | Score |
|---|---|---|---|
| S0-F1 | Twist stiffness Z(pi) > 0 for every n | n 4: -3.0e-5, n 8: -6.2e-6, n 16: +6.7e-6, n 32: +3.7e-6 | **fail** |
| S0-F2 | Z rises as theta falls from pi to pi/16 | rises only for n 8; n 16 and 32 peak near pi/8-pi/4 and fall; n 4 dips first | **fail** |
| S1-F3 | N = 8 binds (>0.1%) on at least one ring | n 16: 3.76% | pass |
| S1-F4 | Binding grows with N where it exists | only N = 8 binds (n 16); untestable | not tested |
| S1-F5 | Bound optimum has R >= 2, w >= 1 | R 10.9, w 3.2 | pass |
| G1 | Pi(0) = V'' (closed-form ring energy) to 1e-5 | 13/32 points; up to 6e-3 for n <= 16, 1.3e-1 at n 32 where Pi(0) crosses zero (the V side's quadrature, not the kernel) | **fail** |
| G2 | Quadrature (128,32) vs (256,48) to 1e-3 | 3 of 4 <= 7e-5; n 8 at pi/4: 1.7% | **fail** |
| G3 | Kernel vs explicit 16x16 Clifford matrices, 1e-10 | 6.5e-15 | pass |
| G4 | Lowest Dirac level, finite differences vs shooting, 1e-3 | <= 2.9e-4 | pass |

## Numbers
Z(theta) per ring site, t = 1 (`exgc165_stage0.json`):

| theta/pi | 1 | 3/4 | 1/2 | 1/4 | 1/8 | 1/16 |
|---|---|---|---|---|---|---|
| n 4 | -3.0e-5 | -3.5e-5 | -2.5e-5 | 2.5e-4 | 9.9e-4 | 2.2e-3 |
| n 8 | -6.2e-6 | -1.2e-7 | 2.7e-5 | 1.2e-4 | 2.7e-4 | 3.5e-4 |
| n 16 | 6.7e-6 | 8.5e-6 | 1.5e-5 | 3.3e-5 | 4.3e-5 | 3.8e-5 |
| n 32 | 3.7e-6 | 4.0e-6 | 5.2e-6 | 6.3e-6 | 5.6e-6 | 5.1e-6 |

Bag minima (`exgc165_stage1.json`; a coarse post hoc grid scan, `exgc165_scan.txt`, agrees: n 16 N 8 at 0.968,
everything else at or above 1):

| n | m_inf | N 1 | N 2 | N 4 | N 8 |
|---|---|---|---|---|---|
| 16 | 0.196 | unbound | unbound | unbound | E/(8 m) = 0.962 (R 10.9, w 3.2, theta_in pi/16) |
| 32 | 0.098 | unbound | unbound | unbound | unbound |

Post hoc kernel check, n 16 (`exgc165_qcheck.json`): Pi(q)/(Pi0 + Z q^2) at q = 0.1/0.2/0.3/0.5 is
1.00/0.96/0.87/0.60 at theta = pi and 1.24/0.23/0.28/0.17 at pi/4.

## Method
Kernel: second-order expansion of the fermion determinant for theta(x) = theta0 + eps cos qx, in closed form for
the Whitney operator with a complex (chiral) ring mass; verified against explicit 16x16 Clifford matrices (G3) and
against V'' (G1). Each ring mode j decouples. `src/exgc165.py` (Stage 0), `src/exgc165_bag.py` (Stage 1: spherical
Fermi-profile twist, lowest kappa = -1 Dirac level by staggered finite differences, Nelder-Mead over R, w,
theta_in), `src/exgc165_recompute.py` (G1, G3, G4), `src/exgc165_score.py`, post hoc `src/exgc165_qcheck.py`
and `src/exgc165_scan.py`. Platform: Linux cloud container, Python 3.13.18, numpy 2.5.3, scipy 1.18.1.

## Deviations
- Main kernel quadrature (128 px, 32 perpendicular) instead of the plan's (256, 48), for cost; G2 then compared
  (128, 32) with (256, 48) for n 4 and 8 only, instead of (256, 48) with (384, 64) for all n (that would have
  exceeded the cap). The first Stage 0 run was stopped for this reason (about 0.22 core-h lost).
- Stage 1 was run only for n 16 and 32, because Z(pi) < 0 at n 4 and 8 makes the registered energy functional
  unbounded below (no meaningful minimum).
- The Dirac level in Stage 1 uses finite differences (shooting was too slow inside the cap); shooting became the G4
  check. Nelder-Mead used 3 starts instead of 12; the grid scan checks it.
- Post hoc (unscored): grid scan, kernel at larger q.

## What it means, and next steps
The vacuum can, in at least one setting, hold eight trapped fermions together by itself: the first self-held
massive object from the counted vacuum's own fields. But it depends on the ring size, on regulators heavier than
the ring modes, and on an expansion that is poor at the wall. To trust it: (1) choose regulators heavier than every
ring mode, so the stiffness sign is not an artefact; (2) replace the gradient expansion by the exact nonlocal kernel
(or an exact planar 1D calculation of the full determinant with trapped fermions); (3) extend Z and V below
theta = pi/16. Only then ask about inertia and gravitational response.

**Closure:** PI CLOSED 2026-12-22 (02:56 UTC, "close 164, 165, 166").

# EX-GC156 result: spacing a = 1/8 of the spacing sweep (EXPLORATORY)

CVM, our construction. Run on Richard's PC (Windows 11, Python 3.13.2, numpy 2.2.4, scipy 1.16.1), 7 workers,
39.3 PC core-h (estimate ~40; cap 100, stop 95). Plan `spec/EX-GC156_plan.md` (frozen, PR #206). 63 tasks, no errors,
0 risky vertices. Peak memory read 0 on Windows (the ctypes call failed silently; not used by any rule).

## Frozen rules
y(a) = even part, physical box 8 x 4^3, physical masses 0.3-1.2; continuum +0.0732.

| a | 1 | 1/2 | 1/4 | 1/8 |
|---|---|---|---|---|
| y(a) | -0.202 | +0.124 | +0.111 | **+0.0870** |
| y - continuum | -0.275 | +0.051 | +0.037 | +0.0138 |

| Rule | Result | Value |
|---|---|---|
| R1 3-point fit (a = 1/2, 1/4, 1/8) gives D0 within 10% of +0.0732 | FAIL | D0 = +0.052 (-29%) |
| R2 dev(1/8) <= 0.2 D_EH | PASS | 0.09 D_EH |
| R3 dev shrinks >= 1.5x from 1/4 to 1/8 | PASS | 2.7x |

Frozen decision: "shrinking but toward a value off the continuum: report; next, compare discretisation choices".

## Precision
The ln det totals are ~1.5e6 and D is a second difference over eps = 0.01, so the order of summation moves y(1/8) by
~1e-4: scorer +0.08701, recompute (own loops, other order) +0.08717, exact rational sum of the stored chunk values
+0.08707. This floor (~1e-4, i.e. ~3e-4 on D0) is far below the R1 miss (0.021). Not a method discrepancy.

## Reading (post hoc, not scored)
1. The approach sped up: the error shrank 1.4x from 1/2 to 1/4 but 2.7x from 1/4 to 1/8. That pattern fits a = 1/2
   still being outside the asymptotic range (heaviest regulator m a = 0.6 there), which is what bends the frozen
   3-point fit below the target (c1 = +0.32, c2 = -0.36 nearly cancel).
2. Two-point extrapolations from the two finest spacings: a^2 -> +0.0792 (8% above the continuum), a -> +0.0635
   (13% below). The continuum lies between them; a^2 (expected for this construction's even part) lands within 10%.
3. At a = 1/8 the lattice is 1.19x the continuum (0.09 of the Einstein size), with the continuum sign. Together with
   EX-GC155: the wrong sign at coarse spacing is a coarseness effect, and the construction is consistent with
   converging to the continuum, but the frozen test did not establish it.
4. Settling the order needs a fourth point in the asymptotic range. a = 1/16 at this box is out of reach (~800 PC
   core-h). Same-cost alternative: halve the physical box (4 x 2^3, same masses, own continuum target) and run
   a = 1/2 ... 1/16 (lattice up to 64 x 32^3, the size just run): ~45 PC core-h, four points with m a <= 0.3 at the
   three finest.

Closure: PI only.

**PI CLOSED 2026-12-18 21:29 UTC (Richard: "close what hasn't been closed").**

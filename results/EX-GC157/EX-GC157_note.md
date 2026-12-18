# EX-GC157 result: spacing sweep to a = 1/16 on the half physical box (EXPLORATORY)

CVM, our construction. Run on Richard's PC (Windows 11, Python 3.13.2, numpy 2.2.4, scipy 1.16.1), 7 workers,
50.8 PC core-h (estimate ~42; stop 60). Plan `spec/EX-GC157_plan.md` (frozen, PR #208). 99 tasks, no errors,
0 risky vertices. Recompute (exact sums of chunk totals, other route) agrees to 3e-15 (a = 1/2, 1/4), 3e-6 (1/8),
1e-5 (1/16): the size expected from rounding of the stored totals.

## Frozen rules
Box 4 x 2^3, physical masses 0.3-1.2, continuum +0.003780 (D_EH = -0.0374).

| a | 1/2 | 1/4 | 1/8 | 1/16 |
|---|---|---|---|---|
| y(a) | -0.00783 | +0.00093 | **+0.00393** | **+0.00396** |
| y - continuum | -0.01161 | -0.00285 | +0.00015 | +0.00018 |
| in units of D_EH | -0.31 | -0.076 | +0.004 | +0.005 |

| Rule | Result | Value |
|---|---|---|
| Q1 3-point fit (1/4, 1/8, 1/16) within 0.05 D_EH (0.0019) | PASS | D0 = +0.00301 (dev 0.00077) |
| Q2 shrink 1/8 -> 1/16 in [3, 5.5] | FAIL | 0.84 |
| Q3 a^2 extrapolation within 0.0019 | PASS | +0.00397 (dev 0.00019) |

Frozen decision: "converges to the continuum, but not at a clean a^2 rate: report".

## Checks after the run
- Continuum target vs finite-difference step: DL 0.01/0.02/0.04/0.08 give +0.003790/+0.003783/+0.003780/+0.003773
  (round-off below 0.04, truncation above): the target is good to ~1e-5, far below the 1.8e-4 residual.

## Reading (post hoc, not scored)
1. The construction reaches the continuum on this box: at a = 1/8 and 1/16 it is within 4-5% of the target, i.e.
   0.5% of the Einstein size of the box, with the right sign. The error fell 4.1x and then 18x (it crossed zero
   between 1/4 and 1/8).
2. The last halving did not shrink it (0.84x): a small leftover of about +1.8e-4 that is flat in a. Its size is
   ~0.005 of D_EH, so it does not matter for an Einstein-coefficient test, but it means the rate is not a clean a^2
   and a tiny a-independent piece (or an error that changes sign) remains. Q2 records that honestly.
3. Together with EX-GC155/156: the wrong-sign response at coarse spacing is a coarseness effect; with the cell
   spacing well below the heaviest Compton length (m a <= 0.15) the construction matches the continuum matter
   determinant. Randomness was not the cause (EX-GC155).
4. Next milestone (Codex's point 4): the long-wave Einstein coefficient, which needs a << 1/m << wavelength at once.

Closure: PI only.

**PI CLOSED 2026-12-18 21:29 UTC (Richard: "close what hasn't been closed").**

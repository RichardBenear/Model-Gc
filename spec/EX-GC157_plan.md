# EX-GC157 plan: spacing sweep to a = 1/16 on a half-size physical box (EXPLORATORY, PI's PC)

CVM, our construction. PI 2026-12-18 13:31 UTC: "Go ahead and implement the plan you and it [Codex] has come up
with" (Codex review of EX-GC156: smaller-box refinement with its own continuum target and frozen predictions;
include an overlap with the original box; watch for the a^2 rate). Frozen with this commit. Claude: all roles.
Closure: PI only.

## Question
EX-GC156 got within 19% of the continuum at a = 1/8 (error shrinking 2.7x per halving), but the frozen 3-point
extrapolation missed (R1), and a fourth fine point at that box costs ~800 PC core-h. On a box half the size in every
direction the same lattices reach a = 1/16. Does the construction extrapolate to the continuum, at the a^2 rate?

## Setup
- Physical box 4 (x2, ripple direction) x 2^3, physical masses 0.3, 0.6, 0.9, 1.2 and their negatives, weights
  (1, -2, 9/7, -2/7); channels cos1, sin1, cos2, sin2 (n = 1, 2) at eps = +-0.01 and flat; even part
  (D(+m) + D(-m))/2.
- Spacings a = 1/2, 1/4, 1/8, 1/16: lattice boxes 8x4^3, 16x8^3, 32x16^3, 64x32^3, lattice masses 0.3a-1.2a. These are
  the EX-GC155/156 lattices (saved combinatorics reused); heaviest m a = 0.6, 0.3, 0.15, 0.075.
- Engine src/exgc155.py unchanged; theta -> -theta halving (EX-GC156) except at Lt = 4 (one phase).
- Precision fix: records keep every block's ln det, and the scorer takes the second difference block by block
  (math.fsum). In EX-GC156 differencing chunk totals (~1.5e6) left ~1e-4 of round-off; here the target is 20x smaller.
  Dev check (B4): block-by-block vs exact sum of totals agree to 4e-8.
- Continuum target (src/exgc157_targets.py, results/EX-GC157/targets.json): **+0.003780**; cutoffs 6/8/10 and grid
  factors 6/8 agree to 2e-6. Long-wave Einstein size of this box D_EH = -0.0374 (target = -0.10 D_EH).
- Overlap with the original box: EX-GC155/156 measured the 8 x 4^3 box at a = 1/2, 1/4, 1/8, so three spacings
  overlap. Reading only: the error coefficients of the two boxes at equal a.

## Rules (frozen)
y(a) = even part; tolerance 0.05 |D_EH| = 0.0019 (the same size, in Einstein units, as EX-GC156's 10% tolerance).
- **Q1 (extrapolates to the continuum):** exact fit y = D0 + c1 a + c2 a^2 through a = 1/4, 1/8, 1/16 gives
  |D0 - 0.00378| <= 0.0019.
- **Q2 (a^2 rate):** |y(1/8) - target| / |y(1/16) - target| in [3, 5.5].
- **Q3 (a^2 extrapolation):** (4 y(1/16) - y(1/8))/3 within 0.0019 of the target.
- **Decision:** Q1 + Q2 -> converges at the expected rate; next, the long-wave (Einstein-coefficient) test at fine
  spacing. Q1 only -> converges, rate not clean; report. Q1 fails -> does not extrapolate to the continuum; next,
  compare discretisation choices (Wilson term).

## Development (cloud, disclosed before the run)
- a = 1/2: y = -0.00783 (wrong sign, dev -0.31 D_EH); a = 1/4: y = +0.00093 (dev -0.076 D_EH). The error shrinks 4.1x
  from 1/2 to 1/4 here (the original box: 1.4x from 1/2 to 1/4, but its heaviest m a was twice as large).
- Forecast if the error is a^2 from a = 1/4 on: y(1/8) = +0.0031, y(1/16) = +0.0036 (Q1-Q3 pass). A stall or a
  wrong limit would show as y(1/16) far from +0.0038 or a shrink factor near 1-2.

## Budget and command
B16 = the EX-GC156 lattice (39.3 PC core-h there), B8 ~2 PC core-h (halved EX-GC155 S4), B2 + B4 < 0.5 -> about
42 PC core-h. In-run stop 60 (GC157_STOP_H). 7 workers (~1.6 GB each). Command:
`$env:MODELG_WORKERS=7; python src/exgc157_run.py run`, then `python src/exgc157_score.py`,
`python src/exgc157_recompute.py`. Records `results/EX-GC157/`.

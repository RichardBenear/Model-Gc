# EX-GC156 plan: spacing a = 1/8 of the EX-GC155 spacing sweep (EXPLORATORY, PI's PC)

CVM, our construction. PI 2026-12-18 04:38 UTC: "yes, and the cap is ok up to 100 core-hr. Use more cores if
possible", after ChatGPT's review of EX-GC155 recommended a targeted refinement study. Frozen with this commit.
Claude: all roles. Closure: PI only.

## Question
EX-GC155 held the physical box (8 x 4^3) and the physical masses (0.3-1.2) fixed and refined the regular lattice. The
even part of D went -0.202, +0.124, +0.111 at a = 1, 1/2, 1/4 against the continuum +0.0732, so the wrong sign is a
coarseness effect, but the approach is slow. Does a fourth spacing show convergence to the continuum value, or a
stall at a value off it (a leftover even-in-mass lattice term)?

## Setup (as EX-GC155 Part S, one more point)
- Lattice box 64 x 32^3 (x2 x transverse), lattice masses 0.0375, 0.075, 0.1125, 0.15 and their negatives, weights
  (1, -2, 9/7, -2/7); channels cos1, sin1, cos2, sin2 at eps = +-0.01 and flat; even part (D(+m) + D(-m))/2.
- Engine src/exgc155.py unchanged. Supercell (4, 4, 64, 4) (= EX-GC155 W64 supercell; the driver reuses its saved
  combinatorics if present), 8^3 = 512 Bloch blocks.
- Halving (checked before the run): ln|det| is exactly even under theta -> -theta (lattice inversion; 2e-13 on four
  phases, two builds, m = 0.3 and -1.2), and no phase is its own partner, so 256 blocks are solved and counted twice.
  On S2 the halved sum equals the full sum exactly and the EX-GC155 PC record to 7e-12.
- Continuum target +0.0732 (EX-GC155 targets_Lam6.0_z6.0.json; cutoff 8 agrees to 1e-5).

## Rules (frozen)
Let y(a) be the even part at a = 1/2, 1/4 (EX-GC155) and 1/8 (this run); dev(a) = |y(a) - 0.0732|.
- **R1 (extrapolates to the continuum):** the exact fit y = D0 + c1 a + c2 a^2 through the three finest points gives
  |D0 - 0.0732| <= 10% of 0.0732. (D0 = 8/3 y(1/8) - 2 y(1/4) + 1/3 y(1/2).)
- **R2 (close at a = 1/8):** dev(1/8) <= 0.2 |D_EH| = 0.030 (the EX-GC155 S1 rule, one step finer).
- **R3 (no stall):** dev(1/4) / dev(1/8) >= 1.5.
- **Decision:** R1 + R3 -> the construction converges to the continuum; next, the long-wave (Einstein-coefficient) test
  at fine spacing. R3 fails -> stall: a leftover even-in-mass lattice term; next, compare discretisation choices
  (Wilson term). R3 passes but R1 fails -> shrinking toward a value off the continuum; report, then compare
  discretisation choices.
- Readings: the a-only and a^2-only two-point extrapolations, plus/minus parts, c1 and c2.
- Forecasts (from EX-GC155 only): if D0 = continuum and the error is c1 a + c2 a^2, then y(1/8) = +0.095 (dev 0.022,
  shrink 1.7). A stall would give about +0.10 to +0.11.

## Budget and command
Cloud dev (before the run): one task with 1 block = 109 s (build ~45 s, 8 LUs ~8 s each); peak memory 1.6 GB per
worker (2.15 GB in the process that also builds the combinatorics); 0 risky vertices. On the PC, EX-GC155 W64 (same
supercell) gave ~6.5-7.3 s per LU. 9 builds x 256 blocks x 8 masses ~ 18,400 LUs -> ~36 PC core-h, plus 63 builds
(7 chunks per build) -> about 40 PC core-h. Cap 100 (PI); in-run stop 95 (GC156_STOP_H). 7 workers (~12 GB in all,
under the 13 GB limit; 63 tasks = 9 full rounds). Command:
`$env:MODELG_WORKERS=7; python src/exgc156_run.py run`, then `python src/exgc156_score.py`,
`python src/exgc156_recompute.py`. Records `results/EX-GC156/`.

# EX-GC151 plan: do evenly spread points carry a graviton mass? (EXPLORATORY, PI's PC)

CVM, our construction. PI 2026-12-16 13:23 UTC: "yes" to planning EX-GC151 (after asking whether removing
randomness brings back a graviton mass or loses relabelling invariance). Plan only: the run needs its own go-ahead
and cap. Frozen with this commit. Claude: all roles.

## Question
The construction is relabelling invariant for any point set. But hard-core points have their minimum distance fixed in
the unrippled geometry: under a ripple they acquire a faint built-in shape, so even an infinitely long, uniform TT
squeeze would cost energy (a graviton mass). Poisson points have no such shape (a volume-preserving squeeze leaves
their statistics unchanged). (1) Is the mass term there on the 0.85 points? (2) Does the Einstein sign of EX-GC149/150
survive on even points that carry no built-in shape?

## Part U: uniform squeeze on fixed points
Channel 'uni': constant volume-preserving TT strain with the tt1 polarisation (det g = 1). On the EX-GC149 box-8
points and probes: Poisson P s0-3 and H085 s0-5. A substrate without a mass term gives the same 'uni' response as
Poisson (the residual Poisson value is a box-shape effect common to all substrates).
Dev reading (disclosed before the run): H085 s0 uni = +16.05, close to its cos1 + sin1 = 15.34 (what a pure mass
term predicts); Poisson uni at box 8 averaged -1.03 in EX-GC147.

## Part R: relaxed points (spacing follows the metric)
`src/exgc151.py`: start from Poisson points fixed in coordinates; 150 gradient steps (step 0.05) on the soft repulsion
sum (1 - d/rc)^4, rc = 1.15, with d the exact geodesic distance in the metric being probed. The point set is then a
smooth function of the metric, built in the rippled geometry itself. Box-5 dev: min/mean nearest-neighbour 0.89/0.95,
flat cells (q < 0.03) 0.31% (H085: 0.22%). Checks: fast build with moving points = full build to 1e-13; second
derivative consistent between delta 0.001 and 0.002 to 1%. Box 8, 6 samples (Poisson seeds SeedSequence
[20261216, 151, 8, s]); channels cos1, sin1, cos2, sin2, uni; EX-GC148 lean estimator.

## Rules (frozen)
- **G1 (mass term on fixed spread points):** uni(H085) - uni(P) >= 3 combined SE.
- **G2 (no mass term on relaxed points):** |uni(R) - uni(P)| < 3 combined SE and < 0.1 x the H085 shift.
- **G3 (Einstein sign on relaxed points):** D(R) <= -3 SE.
- **Decision:** G2 + G3 -> the Einstein sign is a property of even, shape-free substrates; propose box 12 on relaxed
  points. G2 pass with D(R) >= +3 SE -> the restored sign came with the built-in shape. G2 fail -> the relaxed
  points still carry a shape; report. Otherwise inconclusive.
- Readings: D(R) against D(H085) = -0.31; cos1 + sin1 - uni per type.

## Budget and files
Part U ~0.15-0.2 PC core-h per sample (10); part R ~1.4 per sample (the relaxation adds ~45 min) -> total ~10.5.
Requested cap 15 PC core-h; 4 workers (~2 GB each). Driver `src/exgc151_run.py`, scorer `src/exgc151_score.py`,
recompute `src/exgc151_recompute.py`; records `results/EX-GC151/`.

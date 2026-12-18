# EX-GC155 plan: does the construction converge to the continuum on a regular lattice? (EXPLORATORY, PI's PC)

CVM, our construction. PI 2026-12-17 23:45 UTC relayed Codex's support for the regular-grid study (spacing sweep,
wavelength sweep, regular vs random; paired regulators; uniform-strain check; a symmetry check of the continuum code),
following Claude's proposal after EX-GC154. Frozen with this commit. Claude: all roles. Closure: PI only.

## Question
At box 8 the lattice even part (EX-GC153) has the continuum sign but 0.27x-5.8x its size. Is that ordinary
coarseness of the construction, which shrinks with finer spacing and longer waves, or randomness, or a systematic
miss of the construction itself?

## Continuum symmetry check (done, desk)
A pure coordinate change (gauge mode) must give zero. Box 8, cutoff 6, grid 48, step 0.04, regulator sum: gauge
(x0 shift) n = 1/2: 8e-5 / 1.7e-4; gaugez (x2 stretch): 1.8e-3 / 2.0e-3; against the tt1 values -0.261 / -0.084
(D = +0.353). Leak <= 0.5% of the signal.

## Regular lattice and exact solver
- Points: rank-1 lattice x_j = 4 frac(j z / 256), z = (1, 122, 159, 240), repeating with period 4 (density 1,
  nearest neighbour 1.107; D4 is 1.189 but has degenerate cells). Delaunay margin 0.121 (no risky vertices at
  step 0.01).
- The construction is unchanged (src/exgc147 Combi/Geo; only the box may now be rectangular). Metrics depend on x2
  only, so a box (Lt, Lt, L, Lt) is a (4, 4, L, 4) supercell with Bloch phases in x0, x1, x3 (theta = pi(2j+1)/(Lt/4),
  antiperiodic box): ln det = sum over theta of exact sparse-LU ln det. Check: supercell + 8 Bloch blocks = full
  box-8 build to 4e-11 (21494.513863892505 vs ...545).
- Pi = (ln det(+0.01) + ln det(-0.01) - 2 ln det(flat)) / 0.01^2; D = Pi(cos2) + Pi(sin2) - Pi(cos1) - Pi(sin1); even
  part (D(+m) + D(-m))/2 with weights (1, -2, 9/7, -2/7). No sampling noise.
- Continuum targets: exgc137c code on the rectangular torus (src/exgc155_cont.py; identical to exgc137c on a cube).

## Parts
- **A (regular vs random, cubic box 8):** mass ladder s = 1/4, 1/2, 1 and the uniform squeeze. Targets EX-GC154.
- **S (spacing sweep):** physical box 8 (ripple direction) x 4^3, physical masses 0.3-1.2, spacing a = 1, 1/2, 1/4
  (lattice boxes 8x4^3, 16x8^3, 32x16^3, lattice masses x a). One target (continuum is scale invariant with these
  weights): +0.0732 (cutoff 6 and 8 agree to 1e-5).
- **W (wavelength sweep):** spacing 1, masses 0.3-1.2, transverse 8, ripple-direction length 8, 16, 32, 64.
  Targets (cutoff 6, used by the scorer): +0.352 (cubic, EX-GC154), +0.0984, +0.0043, -0.0070 (cutoff 4: +0.0987,
  +0.0043, -0.0065; change <= 5e-4, i.e. <= 0.3% of D_EH).
- Deviations are measured in units of the long-wave Einstein size of each box, D_EH = 6 Lt^3 (2 pi)^2 / L x C_EH,
  C_EH = -7.9e-5 (-1.198 cubic box 8; -0.150 for S; -0.599/-0.299/-0.150 for W16/32/64), because several targets are
  near zero.

## Rules (frozen)
- **A1 (randomness is not the cause):** regular even part at s = 1 within 25% of the EX-GC153 Poisson value (2.059).
- **S1 (converges with spacing):** |even - target| / |D_EH| <= 0.2 at a = 1/4. **S2:** that deviation falls
  monotonically over a = 1, 1/2, 1/4.
- **W1 (converges with wavelength):** |even - target| / |D_EH| <= 0.2 at L = 64. **W2:** monotone over L = 8-64.
- **Decision:** S1 + W1 -> the construction converges to the continuum on a regular lattice; next, the Einstein regime
  and the random substrate at matched settings. S1 only / W1 only -> report which limit works. Neither -> the
  construction (not the randomness) misses the continuum in this range.
- Readings: plus/minus parts, uniform squeeze (A), continuum vs D_EH per box; every build must have 0 risky vertices.

## Development (disclosed before the run; cloud)
- A8 (also the W sweep's L = 8 point): even part +0.0002 / +0.122 / +2.194 at s = 1/4, 1/2, 1 (Poisson EX-GC153: +0.0008 / +0.137 / +2.059;
  continuum +0.0029 / +0.071 / +0.352). So A1 is already known to pass; the regular lattice reproduces the random
  numbers. Uniform squeeze even part -1.17 (s = 1).
- S1 (a = 1): even part -0.202 against target +0.073 (deviation 1.84 D_EH).

## Budget and files
Cloud costs: S4 ~6.8 h (64 Bloch blocks), W64 ~2 h, the rest ~2 h -> ~11 cloud core-h, about 25-30 PC core-h.
In-run stop 80 PC core-h (env GC155_STOP_H). 3 workers (peak ~3 GB each). Command:
`$env:MODELG_WORKERS=3; python src/exgc155_run.py run`, then `python src/exgc155_score.py`,
`python src/exgc155_recompute.py`. Records `results/EX-GC155/`.

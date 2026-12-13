# EX-GC147 plan: one measurement for the paper's next steps 1-3 (EXPLORATORY, cloud first)

CVM (Counted-Vacuum Model), our construction. PI 2026-12-13 16:39 UTC: "yes, go ahead" (write the common test campaign
for next-steps items 1-3, plus item 4 as a gate, as a plan). **Only development checks have been run** (below).
Stage 0 needs its own go-ahead and cap: requested **4 cloud core-h** (in-run stop 3.6). Stages 1 and 2 are costed
here only roughly; each needs a separate go-ahead, with numbers taken from the stage before. Claude: all roles.

## The idea in one paragraph
Items 1-3 of the paper's next steps (cvm-induced-gravity v3.2, Section "Next steps") all need the same thing: how the
4D random spinor vacuum (exact-geodesic construction, EX-GC139/141) responds to a small wavelike change of the
metric, channel by channel (clock rate, shift, gravitational wave), as a function of the wave vector. On the random
substrate no axis is special, so a Euclidean wave vector along any axis is equally a spatial wave or a frequency.
Item 2 (Newton's constant in 4D) reads the long-wave growth of the wave channel. Item 1 (dynamics) reads whether the
response depends only on the length of the 4D wave vector and has Einstein-Hilbert (EH) form; continued to real
frequency, that gives waves at speed 1, radiation with the static G, and a lapse that costs nothing on its own
(GR's constraint). Item 3 (static forecasts) uses the static clock-rate channel plus separately calibrated charges to
forecast the pull between two mass defects, frozen before it is tested. Item 4 (frame) is a gate that takes seconds.
Real-time nonlinear evolution is not part of this campaign.

## Development already done (cloud, ~2.1 core-h incl. ~0.3 lost to a script error; dev seeds 1477xxxxx)
Scripts `src/exgc147_dev.py` ... `src/exgc147_dev5.py`, outputs in `results/EX-GC147/dev`. Not records.
1. **The linear-response formula is right.** Pi = d^2 ln|det K| / d eps^2 along a wave channel, written as
   Tr(K^-1 K'') - Tr(K^-1 K' K^-1 K') with K', K'' from builds at +-delta (delta = 0.01, same points), equals the finite
   difference of exact LU log-determinants to 3e-5 relative per flavour (box 4, TT channel). The Pauli-Villars (PV)
   sum cancels about 1000x (-22.4 per flavour, +0.024 combined).
2. **Iterative solves are cheap.** BiCGStab, mass 0.3, residual 1e-8: 27 iterations, 0.08 s at box 6; 36 iterations,
   1.7 s at box 10 (40,000 unknowns). Sparse LU at box 6 already takes 12 s.
3. **The continuum target works.** Continuum spectral code (`src/exgc137c.py`) at box 4, TT n = 1: Pi = -0.0375
   (converged to 1.4%); the lattice mean of 4 samples is -0.034 +- 0.047.
4. **Placement noise is large, and a phase pair removes most of it.** Per-sample TT values at box 4: +0.024, -0.164,
   +0.046, -0.043 (sd 0.094; the signal is about -0.04). At box 5 one sample gave +0.047 for the cos wave and -0.840
   for the sin wave. The noise is mostly local, so it nearly cancels in **P = Pi(cos wave) + Pi(sin wave) - Pi(uniform
   strain)** on the same points (cos^2 + sin^2 = 1). Box 4, 4 samples: P = 0.095, 0.093, 0.115, 0.160 (sd 0.031, 3x
   lower than one channel, so about 9x fewer samples). Expectation of P: 2 Pi(k) - U, with U the finite-box uniform
   strain response, which does not depend on k. At box 4 the lattice P (0.116 +- 0.016) sits 7 standard errors above
   the continuum value (+0.005), consistent with large lattice corrections at k a = 1.6; this is a reading, and the
   reason the production boxes are 10-12.
5. **The same pair also cuts probe noise** when the same probe vectors serve all three channels and all flavours: per
   probe 0.28 -> 0.10 (box 4) and 0.39-0.53 -> 0.13 (box 5); with distance-1 colouring and spin dilution, 0.055 ->
   0.013 (box 4) and 0.07-0.08 -> 0.039 (box 5). At short wavelength (box 4, n = 2, k a = 3.1) there is no gain, as
   expected.
6. **The geometry build is now the bottleneck.** The exact-geodesic build takes 16 s (flat) to 60 s (curved) at box 4 and
   ~100 s at box 5 per build, roughly in proportion to the number of points, and P needs 9 builds per sample (3 channels x
   0, +-delta). At box 12 that would be many hours per sample. The flat global build takes 67 s at box 10.

So the campaign is affordable only with a faster linear-response build, and only if the noise of P grows no faster
than its signal with box size. Stage 0 builds the first and measures the second before any larger spend.

## Construction (unchanged physics)
- Engine `src/exgc139.py` (exact Riemann-normal-coordinate stars, geodesic edge lengths and directions, Spin(4) lift
  of parallel transport), Wilson r = 1, antiperiodic spinors, unit-density Poisson points on the L^4 torus.
- Vacuum: one physical Dirac flavour plus three PV partners, masses (0.3, 0.6, 0.9, 1.2), weights (1, -2, 9/7, -2/7),
  which cancel STr 1, STr M^2 and STr M^4 (the EX-GC140 spectrum; lattice = continuum in 2+1D there). Induced action
  W = -sum_f c_f ln|det K_f|.
- Observable per sample and channel: Pi = d^2 (sum_f c_f ln|det K_f|) / d eps^2 at eps = 0 for g = flat + eps h(x),
  points fixed (remapped with the density for volume-changing channels, as in EX-GC140), and the phase pair P.

## Channels (wave vector k = 2 pi n / L along x2 unless stated; Euclidean, every axis can be called time)
| tag | metric (cos and sin phases, plus the uniform strain of the same polarisation) | static reading (time = x0) | dynamic reading (time = x2) | EH at order k^2 |
|---|---|---|---|---|
| TT | `tt1`: g01 = eps cos(k x2), det g = 1 | transverse shift (frame dragging) | gravitational wave, frequency k | nonzero, sets G |
| CF | `conf1`: conformal, volume kept | scalar (trace) mode | same | opposite sign to TT, ratio fixed by one G |
| LP | `lapse` (new): g00 = 1 + eps cos(k x2) | static clock-rate wave | rank-one transverse | **zero** (a constraint) |
| NW | `newton` (new): g00 = 1 + 2 eps c, g_ii = 1 - 2 eps c | the 37B weak-field family | - | nonzero, same G (gamma = 1) |
| TD | TT with k along the (x0 + x2) diagonal (new) | mixed time-space wave vector | - | same function of k^2 as TT |

The continuum target for every channel and phase comes from `src/exgc137c.py` (finite antiperiodic box, finite
differences at +-delta), so no EH factor is quoted by hand; LP's zero at order k^2 also checks that code. TD needs a
metric depending on two coordinates: the Christoffel table is extended to depend on the phase k.x.

## What each item reads
- **Item 2 (G in 4D):** fit P(n) = 2V (A k^2 + B k^4) - U over n = 1, 2, 3 at one box (U is a common intercept, so A
  comes from the k dependence and does not need U). A gives 1/(16 pi G); reading A_lattice / A_continuum.
- **Item 1 (dynamics):** (i) TD lies on the TT fit at its own |k| (4D isotropy: the continued kernel depends on
  q^2 - omega^2, so waves move at speed 1 with the static G); (ii) LP consistent with zero at order k^2; (iii) CF/TT
  and NW/TT equal their EH ratios (one G for waves, scalars and the static field). Euclidean only, as in the paper.
- **Item 3 (static forecasts):** Stage 3 below. **Item 4 (frame):** gate G0.

## Stage 0 (this go-ahead): build the tool, check it, measure the noise. Cap 4 cloud core-h, stop 3.6
1. **G0, frame choice (item 4).** Build the curved complex with a random local rotation of the frame at every vertex
   (vierbein Lambda_i sqrt(g) instead of sqrt(g)). ln|det K| must equal the symmetric-frame build to 1e-9 relative at
   all four masses, box 4, TT and CF, two samples. Seconds.
2. **G1, fast linear-response build.** Keep the combinatorics (edges, star simplices, facet triangulations) of the
   eps = 0 build and re-evaluate only the geometry at +-delta: exact geodesic normal coordinates for existing
   neighbour pairs only, circumcentres of the fixed simplices, facet volumes from the fixed triangulations, transports
   along existing edges. Pass: K(+-delta) equals the full `exgc139` build to 1e-8 relative on edges present in both,
   at boxes 4 and 5, 3 samples each, TT and CF; edges present in only one build (Delaunay flips within delta) are
   counted, and their effect on P is below 1e-3 of P's probe error. Target speed-up >= 5x (a reading).
3. **G2, stochastic estimator.** BiCGStab (residual 1e-8), the same probes for all channels and flavours, distance-1
   colouring with spin dilution (plain probes as a fallback), finite differences with the same delta in the estimate
   and in the exact reference (Richardson check at delta and delta/2). Pass: at boxes 4 and 5 (exact references by
   LU), every sample's P within 3 of its own standard errors of the exact value, and the mean squared z-score in
   [0.4, 2.0] (10 samples per box).
4. **G3, continuum targets.** Continuum Pi for TT, CF, LP, NW (cos, sin, uniform) at boxes 4, 5, 10, 12 and n = 1-3,
   converged in cutoff and grid to 1% (TT, CF, NW) or to 1e-3 of TT (LP).
5. **N1, noise and cost of P (the go/no-go).** TT, n = 1: P for 16 samples at box 4, 10 at box 5 and 6 at box 6
   (interleaved; the stop rule may cut box 6), each with probe noise below a quarter of the box-4 placement sd.
   Readings: sd of P per sample at each box and its exponent in L; probe solves per sample for probe noise at half the
   placement noise; seconds per sample with the fast build. Readings only, not pass/fail.
6. **Projection rule (frozen now).** From N1, project the samples and cloud core-h for a +-10% A (TT, n = 1-3) plus
   CF n = 1 at box 10. If that minimal set costs at most 60 cloud core-h (or 150 PC core-h), propose Stage 1. If not,
   stop and report; the options then are more variance reduction or a smaller goal (sign and size of G only).

## Stage 1 (needs its own go-ahead): box-8 pilot, ~2-5 core-h
TT n = 1, 2 and CF n = 1 at box 8, about 20 samples, with the Stage 0 tool. Confirms the projection at a box where
k a is below 1, and gives the first lattice/continuum ratio for A. Stage 2 tolerances are frozen after this stage and
before Stage 2 runs.

## Stage 2 (needs its own go-ahead): production at boxes 10 and 12
Channels TT (n = 1-3), CF (n = 1, 2), LP (n = 1, 2), NW (n = 1, 2), TD (one point). Forecast forms, fixed now
(tolerances from Stage 1): F1 A_lattice / A_continuum = 1; F2 no graviton mass (P's k dependence has no k^0 term
beyond the continuum U); F3 TD on the TT fit; F4 LP's order-k^2 coefficient consistent with zero and below a fixed
fraction of TT's; F5 CF/TT and NW/TT equal their continuum ratios.
**Rough cost, from the development numbers:** the full list at boxes 10 and 12 looks like a few hundred cloud
core-h; the minimal set at box 10 alone perhaps 50-150. Both depend on N1's noise exponent and G1's speed-up, which
is why Stage 0 comes first.

## Stage 3 (outline; its own plan after Stage 2): the frozen static pair forecast
Static mass defects in Euclidean 4D are lines along x0 (raised mass on vertices within a radius of the line), so a
pair at spatial distance d interacts like Newton's 1/d in 3D. Steps: (1) calibrate one defect's charge Q as its
one-point response to the NW field (Tr K^-1 dK/dphi, probe estimator), on samples not used later; (2) forecast the
pair energy from Q and the Stage 2 NW kernel, frozen in a commit; (3) test on held-out samples by minimising W over a
long-wave NW field with two defects (Newton iterations with the Stage 2 kernel as preconditioner), at three
separations and two strengths, as in EX-GC92/93. Knots on the random substrate come after this.

## Records and reproducibility
Seeds from numpy SeedSequence (entropy 20261213, study 147); one JSON record per sample under results/EX-GC147;
platform recorded. Every stage gets a scorer and a separate recompute path (exact LU at small boxes; an independent
re-estimate with fresh probes at larger boxes). EXPLORATORY: results choose operating points and inform the paper's
next-steps text; a claim of G in 4D needs the Stage 2 forecasts.

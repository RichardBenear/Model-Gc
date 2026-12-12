# EX-GC143 plan: does light's speed depend on its energy on the random substrate? (EXPLORATORY, cloud)

CVM, our construction. PI 2026-12-12: "let's try 1 first" (idea 1 of the coordinator's list: grain effects on light).
**Not run.** Needs a go-ahead and a cap: requested **2.5 core-h in the cloud** (in-run stop 2.2; estimate ~1.9 with the recompute).
Engine `src/exgc143.py`, driver `src/exgc143_run.py`, scorer `src/exgc143_score.py` and separate recompute
`src/exgc143_recompute.py` are frozen with this commit.

## The question, and what is already settled before any run
Fermi and LHAASO gamma-ray bursts rule out a photon speed that changes **linearly** with energy at the Planck scale
(LHAASO GRB 221009A: E_QG,1 > 10 E_Planck, 95%). A **quadratic** change is far less constrained (same burst:
E_QG,2 > 6e-8 E_Planck; superluminal photons would also decay to e+e-, which LHAASO's 1.42 PeV photon bounds at
E_LV,2 > 2e15 GeV ~ 1.6e-4 E_Planck). Sources: arXiv 2402.06009 (PRD 109, L081501), arXiv 2105.07967.

Desk facts that fix the headline answer (honest framing for the PI):
1. **A linear term is forbidden by symmetry, on any of the substrates.** The counted Maxwell action is even under time
   reversal and parity. For each sample, the Bloch problem at -k is the complex conjugate of the one at +k, so
   omega^2(k) = omega^2(-k) exactly, and an isolated eigenvalue is analytic in k: omega^2 = k^2 (1 + alpha (ka)^2 + ...).
   No odd power of k can appear. A linear (n = 1) effect would need a parity-odd (CPT-odd, birefringent) term that the
   model does not have. So the model passes the strongest bound by construction; the run checks this numerically.
2. **Even the regular lattice passes the present bounds** if the grain is near the Planck length: its effect is
   quadratic. So the bounds do not separate regular from random. What separates them is **direction dependence**
   (the regular lattice has an anisotropic, partly superluminal quadratic term) and, in 4D, whether any dispersion
   survives at all.
3. **Which substrate matters.** The CVM's random-substrate tests so far (GC133E, 137, 141) are Euclidean 4D Poisson
   sprinklings. A Euclidean ensemble that is statistically rotation-invariant in 4D gives an averaged kernel that
   depends only on p^2; continued to real time this is Lorentz-invariant, so the averaged photon has no dispersion at
   any order. This is the analogue of the causal-set argument (a Lorentzian sprinkling), but it is an argument about
   **ensemble averages after Wick rotation**, not real-time propagation through one realisation. A substrate that is
   random only in space (ticks in time) is the other natural reading; it has a preferred frame and generically a
   quadratic, direction-independent term. This plan computes both, and the regular lattice as the control.

## Construction (src/exgc143.py)
- Substrates as in GC133E/137: Poisson points at unit density on a periodic box (a = 1), periodic Delaunay
  complex; regular control = Kuhn (Freudenthal) triangulation of the cubic lattice, same density.
- Photon = 1-form A on edges, Whitney (Galerkin) mass M1, Maxwell operator K = d1^T M2 d1 (exact gauge invariance:
  K d0 = 0). Bloch twist: the field on a periodic image R picks up exp(i k.L R), so the lowest modes carry wave vector k.
- **Stage A, space-random, continuous time (d = 3):** omega^2 = eigenvalues of M1^-1 K on the coexact (transverse)
  subspace; two polarisations. Real-time dispersion directly.
- **Stage B, Euclidean 4D (d = 4):** lam(p) = the same eigenvalue problem in 4D, three transverse polarisations;
  isotropy over 4D directions is what makes the continued dispersion vanish.
- Read-out r = (lam/k^2 - 1)/k^2 per polarisation, direction and k: the quadratic coefficient alpha in
  omega^2 = k^2 (1 + alpha k^2). Group velocity v = 1 + (3/2) alpha (ka)^2.
- Production route: shift-invert of K - sigma M1 with sigma just below k^2 (gradient null modes sit at -sigma and are
  filtered by an exact coexact test). Separate route (gate G2 and recompute): gauge penalty K + 50 Q,
  Q = M1 d0 D0^-1 d0^+ M1, which vanishes exactly on coexact forms, shift-invert at 0.

## Development (before this plan; cloud, ~0.1 core-h, dev seeds 1437xxxxx, `results/EX-GC143/dev/`; not scored)
| substrate | d | L | samples | alpha (pol, dir mean, k .1) | A = r[111..] - r[100..] | mean pol. split |
|---|---|---|---|---|---|---|
| regular (Kuhn) | 3 | 3 | 1 | +0.0199 | **+0.0976** ([100] -0.051/-0.007, [111] +0.069) | 0.022 |
| random | 3 | 6 | 8 | -0.0244 (sd .0033) | +0.0018 +- 0.0025 | 0.0070 |
| random | 3 | 8 | 6 | -0.0238 (sd .0013) | +0.0006 +- 0.0014 | 0.0046 |
| regular (Kuhn) | 4 | 3 | 1 | +0.0315 | **+0.1228** ([1000] -0.073/-0.008, [1111] +0.093) | 0.033 |
| random | 4 | 4 | 4 | -0.0402 (sd .0026) | **-0.0030 +- 0.0007** | 0.016 |
Findings that set the forecasts:
1. r is constant in k from k = 0.025 to 0.2 to a few 1e-4 (e.g. -0.02911, -0.02912, -0.02916, -0.02932): no 1/k
   term, i.e. no linear speed change; the speed tends to exactly 1 as k -> 0 in every sample, direction and
   polarisation (Whitney forms contain the constant fields exactly), so a single sample has no O(1) anisotropy.
2. Space-random: quadratic term negative (light slightly **slower** at high energy), alpha ~ -0.024, the same in all
   directions within noise; the regular lattice is anisotropic and **superluminal** along [111].
3. 4D Euclidean random at L = 4: a small direction dependence, -0.003 (2.4% of the lattice's 0.123), 4 SE. The
   ensemble is exactly rotation-invariant in infinite space, so this can only come from the periodic box (box
   momenta 2 pi/L = 1.6 are at the grain scale). Forecast below allows it; L = 5 is a reading on whether it fades.
4. Earlier expectation that Galerkin eigenvalues lie above k^2 (min-max) is wrong for Maxwell edge elements; the
   random substrate gives eigenvalues below k^2.
Two solver routes agree to 1e-11 (relative to k^2); +k and -k agree exactly.

## Points (production seeds 1430xxxxx; samples interleaved by point in this order, so a stop cuts B4L5 first)
| tag | substrate | d | L | samples | directions (k values) |
|---|---|---|---|---|---|
| A3R | regular | 3 | 3 | 1 | [100], [110], [111] (k .025, .05, .1, .2) |
| B4R | regular | 4 | 3 | 1 | [1000] (.05, .1), [1100] (.1), [1111] (.05, .1) |
| A3L4 | random | 3 | 4 | 40 | as A3R (small-box control) |
| A3L8 | random | 3 | 8 | 40 | as A3R |
| A3L12 | random | 3 | 12 | 16 | as A3R |
| B4L4 | random | 4 | 4 | 40 | [1000] (.1), [1100] (.1), [1111] (.05, .1) |
| B4L5 | random | 4 | 5 | 12 | [1000], [1111] (.1) |
All k are below pi/L, so the twisted photon is the lowest transverse mode.

## Gates (must pass for the forecasts to count; gate job on its own first)
- G1 gauge and symmetry: |K d0| < 1e-10 and K, M1 Hermitian to 1e-9 (regular and random, 3D and 4D).
- G2 two routes (production vs gauge penalty) agree: |delta lam| / k^2 < 1e-8.
- G3 +k and -k give the same eigenvalues to 1e-12 (relative to k^2).
- G4 every row finds d - 1 coexact photon modes; no job fails.

## Forecasts (frozen; alpha, A, split use k = 0.1)
- **F1 no linear term (3D random, every sample, direction and polarisation):** fit r(k) = b2 + b1/k + b4 k^2 over the
  four k; |b1| < 1e-5. (A linear speed change b1 (E/E_a) would need b1 below ~0.1 for a Planck-scale grain.)
- **F2 exact speed at low energy:** |r| <= 0.1 in every row of every random sample (no O(1) direction or
  polarisation dependence of the speed in any single sample).
- **F3 space-random quadratic term:** mean alpha in [-0.030, -0.018] at L = 8 and 12, and |alpha(12) - alpha(8)| < 0.003.
- **F4 space-random isotropy:** |A| = |r[111] - r[100]| < 3 SE and < 0.005 (5% of the lattice's 0.098) at L = 8 and 12.
- **F5 self-averaging:** sd(alpha) L12/L8 (16 and 40 samples) in [0.35, 0.75] (volume scaling gives 0.54) and mean polarisation split
  L12/L8 in [0.35, 0.80].
- **F6 4D Euclidean random:** mean alpha < 0 (by 3 SE) and |A| = |r[1111] - r[1000]| <= 0.006 (5% of the lattice's
  0.123) at L = 4 and at L = 5 if reached.
- **F7 4D linear check:** |r(.05) - r(.1)| < 1e-3 on [1111] for every B4L4 sample.
Readings (not scored): the regular-lattice numbers; A at A3L4 (small-box control); A at B4L5 vs B4L4 (does the
4D box effect fade?); conversion to the observational bounds below.

## What it can and cannot support
- Can: the photon has no linear energy dependence on any CVM substrate (symmetry, checked numerically); on a
  space-random substrate the leading effect is quadratic, isotropic and subluminal with a measured coefficient; the
  4D Euclidean random substrate shows no direction dependence beyond a small box effect, so its continued averaged
  kernel has no dispersion at this order; the regular lattice is anisotropic and partly superluminal.
- Conversion (reading): v = 1 + (3/2) alpha (E/E_a)^2, E_a = hbar c / a, so E_QG,2 = E_a / sqrt|alpha|. With
  alpha ~ -0.024, E_QG,2 ~ 6.5 E_a; the LHAASO bound needs a < ~1e8 Planck lengths. Regular [111] (superluminal,
  alpha ~ +0.069): photon decay needs a < ~2e4 Planck lengths. A CVM grain of a few to ~100 Planck lengths passes
  both by many orders.
- Cannot: real-time propagation through one 4D realisation (the 4D statement is about Euclidean ensemble averages);
  attenuation by scattering (finite periodic samples have real eigenvalues; a Rayleigh estimate, mean free path
  ~ 1/(k^4 a^3), is ~1e36 m for 100 GeV photons at Planck a); a discrete time step (Stage A uses continuous time;
  a tick tau adds its own quadratic term ~ (omega tau)^2/24); the counted lapse weights (flat space here, N = 1).

## Cost
Pipeline checked end to end on scratch records (one or two samples per point, not science, not kept), under 4-worker
load: per sample A3L8 ~14 s, A3L12 ~210 s, B4L4 ~26 s, B4L5 ~125 s, gate job 82 s; recompute (every 8th sample,
[111]/[1111] at k .1, B4L5 excluded) ~0.1 core-h. Estimate ~1.8 core-h for the run plus ~0.1 recompute. Cap
requested 2.5, in-run stop 2.2 (reserve 400 s per busy worker), leaving room for the recompute.
Run: `MODELG_WORKERS=4 python src/exgc143_run.py run 2.2`, then `python src/exgc143_recompute.py`, then
`python src/exgc143_score.py`.

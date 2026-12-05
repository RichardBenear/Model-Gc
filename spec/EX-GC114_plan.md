# EX-GC114 plan — Lorentzian check of the CVM tensor sector: is there a ghost below the pair threshold?

2026-12-05 | EXPLORATORY | Claude | Richard: "We can shorten the Counted-Vacuum Model to CVM. Go ahead with the Lorentzian check." (17:50 UTC). That is the go-ahead; no cap was named, so the default **2 core-h** applies, with an in-run stop at 1.9. CVM = the counted-vacuum model, our construction.

## Why

GC108–GC113 tested the CVM's induced gravity in Euclidean signature only. Codex's open caveat since GC108 is that the Euclidean determinant identity does not show that the bosons are positive-norm, physical fields in real time.

In the CVM the bosonic form multiplet has W_B = −W_F(M). Its whole metric response is minus a Dirac–Kähler fermion's. A Dirac–Kähler fermion is four ordinary Dirac fields, which are positive-norm. So the bosons enter the graviton's spectral function with negative weight, like Pauli–Villars regulators, but with masses at the matter scale.

The Lorentzian question is therefore concrete: does that negative weight put a ghost (a negative-residue pole) into the induced tensor propagator below the pair threshold?

## The test

**The kernel.** Along a purely temporal momentum Q, the subtracted tensor kernel is
F(Q²) = [Π(Q) − Π(0)]/Q̂², with Q̂² = 4 sin²(Q/2) (the axial × polarisation).
The Euclidean TT inverse propagator is Π(0) + Q̂² F(Q²).

**Positivity.** For positive-norm matter with no local q⁴ term, F(Q²) = ∫ ρ(s) / [s (s + Q²)] ds with ρ ≥ 0, so F decreases with Q². Two consequences follow:
- F′(0) > 0 means net negative spectral weight, i.e. not positive-norm.
- Continued to real frequency (Q² → −ω², at zero spatial momentum), F(−ω²) stays above F(0) for positive ρ. So the only pole below threshold is the graviton's.

**The continuation.** Below the lightest pair threshold (ω < 2μ) the kernel is analytic in Q², with radius 4μ². So the continuation is a convergent Taylor series. I fit F(Q²) on Q ≤ 1.5μ and evaluate F(−ω²). A zero at ω = m_gh < 2μ is a massive spin-2 pole. Its residue has the opposite sign to the graviton's, which makes it a ghost.

**Development check (discarded; C, μ = 0.1, L = 20, × polarisation, F relative to Q = 0.02):**

| Q | 0.05 | 0.1 | 0.15 | 0.2 | 0.3 | 0.45 | 0.6 | 0.8 |
|---|---|---|---|---|---|---|---|---|
| F/F(0.02) | 1.089 | 1.340 | 1.565 | 1.731 | 1.695 | 1.456 | 0.700 | 0.674 |

- **C:** F rises 73% up to the threshold Q ≈ 2μ, so F′(0) > 0.
- **A single Dirac–Kähler fermion (m = 0.1 or 0.3):** F falls monotonically, as positive-norm matter should. (It is concave, because a single flavour carries a lattice-regulated local q⁴ term; the balanced sums cancel its coefficient through STr 1 = 0.)
- **The extrapolated zero.** Linear extrapolation of C's slope puts F(−ω²) = 0 near ω ≈ 1.5μ, below the 2μ threshold.
- **Spectrum A.** GC112's q-dependence (+0.76% at q = 0.02, μ = 0.1) gives F′(0) > 0 too, with a zero extrapolated near 2.3μ. That is at or beyond threshold, so it is not decided.

## Method

- **Engine unchanged.** `exgc108.respEw` (Whitney, mapped grid a = 0.9, centre placement), tensor X.INV['xy'], momentum along Euclidean time.
- **Momenta.** Q/μ ∈ {0, 0.05, 0.1, 0.2, 0.35, 0.5, 0.75, 1.0, 1.5, 2, 3, 5}. Q = 0 is the uniform subtraction.
- **Runs, in priority order:**
  1. C at μ = 0.1, L = 20: all 12 momenta.
  2. C at μ = 0.1, L = 24, at Q/μ ∈ {0, 0.5, 1.5}: grid check.
  3. A at μ = 0.1, L = 20: all 12.
  4. C at μ = 0.05, L = 24, at Q/μ ∈ {0, 0.1, 0.2, 0.5, 1, 1.5, 2, 3}: scaling.
- **Fit.** F(x) = Σ_{k=0..4} c_k x^k, with x = Q²/μ², on the points with Q/μ ∈ [0.05, 1.5], 8 for runs 1 and 3. Q² here means Q̂². The ghost mass m_gh is the smallest y > 0 with F(−y) = 0, and the residue sign comes from d/dω² of the propagator. A [2/2] Padé fit is the cross-check.
- **Files.** `src/exgc114.py` (run), `src/exgc114_score.py`, `src/exgc114_recompute.py`. The recompute solves the weights afresh, refits F by least squares in a different basis (Chebyshev), and repeats the zero search independently.

## Scored predictions

| | Prediction | Role |
|---|---|---|
| S1 | **Sound.** (a) C, μ = 0.1, L = 20, Q = 0.01 reproduces GC113's temporal xy record to ≤ 1e-12. (b) Imaginary parts ≤ 1e-12. (c) F at Q/μ = 0.5 and 1.5 changes ≤ 0.5% from L = 20 → 24. (d) The degree-3 and degree-4 fits, and the Padé, give m_gh within 5% of each other, when a zero exists. | grid and continuation |
| P0 | **Control.** A single Dirac–Kähler fermion (m = 0.1) has F′(0) < 0. | positive-norm matter behaves as expected |
| P1 | **The graviton pole.** F(0) > 0 for A and C, so the massless tensor pole has positive residue. | the graviton is healthy |
| P2 | **Negative spectral weight.** F′(0) > 0 for both balanced spectra (A and C, μ = 0.1). | the Hodge-form bosons are not positive-norm |
| P3 | **A ghost below threshold (C).** F(−ω²) = 0 at m_gh/μ ∈ [1.2, 1.8] at μ = 0.1, with residue opposite to the graviton's. At μ = 0.05, m_gh/μ agrees with μ = 0.1 within 5%. | a massive spin-2 ghost at the matter scale |
| P4 | **A is less affected.** A has no zero of F(−ω²) below 1.8μ. | the ghost mass depends on the spectrum |

**Priors:**
- S1, P0, P1: high.
- P2: high for C; moderate to high for A.
- P3: moderate. The development extrapolation was linear only.
- P4: moderate.

**Reported, not scored:**
- F over the full Q range, including above threshold;
- A's zero if it lies at 1.8–2μ;
- the graviton's tachyonic-mass shift from the uniform term (GC113);
- the + polarisation (not computed).

## Frozen interpretation

- **P2 and P3 pass.** The CVM vacuum, built with Hodge-form bosons (W_B = −W_F), is not positive-norm. Its induced tensor propagator has a massive spin-2 ghost at about 1.5 times the lightest matter mass, below the pair threshold.
  - Gravity well below the matter scale (ω ≪ μ) is unaffected, with one light cone and one G as before. But the theory is not healthy at the matter scale.
  - For the mechanism goal, the bosons must be replaced by positive-norm ones while keeping STr 1 = STr M² = STr M⁴ = 0, for example constrained massive forms or the bosons of twisted lattice supersymmetry, and the check repeated.
- **P2 fails for C.** The rise seen in development was a grid or lattice artefact; report F.
- **P2 passes and P3 fails.** There is negative spectral weight, but no ghost below threshold. Report where F(−ω²) is smallest.
- **P4 fails.** A also has a sub-threshold ghost.
- **P0 fails.** The positivity diagnostic is not reliable on this lattice. Do not read P2–P4.
- **S1 fails.** Fix before reading.

## Budget

- Costs: about 30 s per response at L = 20 and 63 s at L = 24, under 4-way load.
- Run 1: 5 flavours × 12 momenta, about 0.5 core-h.
- Run 2: 5 × 3, about 0.26 core-h.
- Run 3: 3 × 12, about 0.3 core-h.
- Run 4: 5 × 8, about 0.7 core-h.
- Total about 1.76 core-h.
- **Cap 2 core-h**, with an in-run stop at 1.9; runs go in priority order.
- Development so far: about 0.08 core-h.

## Limits

- Zero spatial momentum only. The light cone itself was established in GC112–GC113.
- The × polarisation only.
- The continuation is valid only below 2μ.
- On the lattice, positivity holds only if the action is reflection positive; P0 tests this for the fermions.

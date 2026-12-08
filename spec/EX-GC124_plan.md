# EX-GC124 plan — remove the CVM's lattice graviton mass without tuning, then check the tensor sector for ghosts

2026-12-08 | EXPLORATORY | Claude | PLAN ONLY, NOT RUN. Richard: "yes, go ahead" (15:46 UTC) to planning this step. Needs his go-ahead and a compute cap before anything runs. Requested caps: Part A 4 core-h (stop 3.8), Part B 4 core-h (stop 3.8). Cloud container (4 workers) or the PC. CVM, our construction.

## Why

The CVM paper's tensor sector (GC116–119) has two open items, both named in its Limits section.

1. **A raw graviton mass.** The unsubtracted transverse-traceless (TT) response keeps a uniform term Π(0). In GC118's design (physical spinor fermions 0.1, 0.2, 0.3; spinor Pauli–Villars (PV) fields 0.4, 0.5, 0.6 with STr M⁰,², ⁴ = 0) it is a **tachyonic graviton mass m_g ≈ 2.98μ**. GC119 made it vanish only by mixing two designs after seeing the data (one tuning). GC121 then showed it is not the cosmological constant: the engine measures along g = exp(h), so a covariant Λ√g cannot enter the TT channel. It is a non-covariant **lattice** term.
2. **The ghost check is narrow.** GC118/119 continued one polarisation at zero spatial momentum below 2μ. A ghost-free claim needs both polarisations, nonzero momentum, the sign of the spectral weight and residues, and a convergence check.

## Part A — does the graviton mass vanish as the masses shrink relative to the lattice?

### The argument (frozen before any new number is computed)

Per flavour, the lattice TT uniform term is a function f(m) of the mass in lattice units. Its expansion in m has polynomial terms m⁰, m², m⁴, m⁶, … and logarithms. The logarithms come from loop momenta between m and the cutoff, where the lattice fermions are already continuum-like and covariant, so they cannot multiply a non-covariant term until the first lattice correction: the first allowed log is m⁶ ln m² (an a² correction). With STr M⁰,², ⁴ = 0 the balanced term is therefore

  Π(0) ≈ c₆ STr M⁶ + d₆ STr M⁶ ln M² + O(M⁸).

Scale every mass by s (same weights, which stay valid because the supertrace conditions are homogeneous):
- Π(0) ∝ s⁶ (up to a log),
- the stiffness F(0) ∝ STr M² ln M² ∝ s² exactly in the continuum (STr M² = 0 removes the ln s piece),
- so **m_g/μ ∝ s** asymptotically: the graviton mass is an O(Ma) lattice artefact that vanishes in the continuum limit at fixed mass ratios. No supertrace condition beyond GC118's three and no tuning.

Precedent: GC113's Hodge spectrum C (same structure) gave m_g/μ = 1.41, 0.95, 0.58 at μ = 0.2, 0.1, 0.05, an effective exponent 0.57 then 0.71, rising toward 1. GC118's design has heavier PV masses (up to 0.6), so it is further from the asymptotic regime.

### Design

GC118 design A, scaled. All flavours spinor-coupled (`exgc116.resp`, Whitney rule, mapped grid a = 0.9).

| s | μ | physical (+1) | PV (−10.80, +11.09, −3.29) | grid |
|---|---|---|---|---|
| 1 | 0.1 | 0.1, 0.2, 0.3 | 0.4, 0.5, 0.6 | existing GC118 records, L 20 |
| 1/√2 | 0.0707 | 0.0707, 0.1414, 0.2121 | 0.2828, 0.3536, 0.4243 | L 24 |
| 1/2 | 0.05 | 0.05, 0.10, 0.15 | 0.20, 0.25, 0.30 | L 28, gate L 32 |

The 4-PV designs M6 (STr M⁶ = 0) and M4ln (STr M⁴ ln M² = 0) from GC119 are scored from the same records plus one extra mass 0.7s (responses are linear in the weights). They are **reported, not scored**: they are not needed if the main prediction holds.

Observables, with the external momentum scaled with μ (q = 0.1μ):
- Π(0) (uniform xy), F(0) (temporal xy at q), m_g/μ = √(|Π(0)|/F(0))/μ and the sign of Π(0). All three s.
- At s = 1/2 only: one G 2K₊/K_N (GC117 method, with lapse), and the [111]× tensor speed (GC118's worst channel).

### Scored predictions (Part A)

| | Prediction | Prior |
|---|---|---|
| S1 | Grid gate: at s = 1/2, balanced Π(0) and F(0) change ≤ 2% between L 28 and L 32 | moderate–high |
| A1 | **The graviton mass shrinks with s:** m_g/μ at s = 1/2 ≤ 0.75 × 2.98 = 2.24, with s = 1/√2 between s = 1 and s = 1/2 | moderate–high |
| A2 | **Exponent:** the log–log slope of m_g/μ against s over the three points lies in [0.5, 1.5] | moderate |
| A3 | **G scales with the PV scale:** F(0)/s² at s = 1/2 equals GC118's 3.096e-4 within 5% | moderate–high |
| A4 | **Covariance improves:** at s = 1/2, \|2K₊/K_N − 0.25\| < 0.0053 and \|c[111]× − 1\| < 0.018 (both GC118's values at s = 1) | moderate |

Reported, not scored: the sign of Π(0) at each s (forecast: stays tachyonic for design A; shrinking, not flipping); M6 and M4ln at each s; the s → 0 extrapolation of m_g/μ.

### Frozen reading (Part A)

- **S1, A1, A2 pass.** The raw graviton mass is a lattice artefact of order (Ma), removed by the continuum limit at fixed mass ratios. No tuning. The paper can say the raw tensor spectrum becomes massless in the continuum limit, with the measured exponent.
- **A1 passes, A2 fails low (slope < 0.5).** It shrinks, but slower than an a² artefact. Either the series is pre-asymptotic or a non-covariant log term exists; the next step is a smaller s (s = 1/4 needs L ≈ 40+, a PC job).
- **A1 fails.** The term does not scale away: it is not an ordinary a² artefact. Then it needs a counterterm or a different regulator, and the paper keeps "one tuning".
- **S1 fails.** A1/A2 are unresolved at s = 1/2; fix the grid before reading.
- A3/A4 failing with A1 passing would mean the artefact goes but covariance does not improve; reported as such.

## Part B — the Lorentzian ghost check on the spinor + PV design

The ghost check is done at s = 1 (μ = 0.1, GC118 design A), where the lightest fermion converges at affordable L. The ghost question concerns F (the derivative part of the kernel); the uniform term is Part A's subject, and Part B subtracts it and reports the raw result beside it.

Two facts organise the check:
- Below the first PV pair threshold 2 × 0.4 = 8μ, only the three physical fermions have spectral weight. The PV fields act there as smooth local terms. So **positive spectral weight in that window = positive weight of each physical flavour.**
- A ghost is a zero of the inverse propagator with the wrong-sign residue. Below 2μ it would be a real zero; GC114 found one for the Hodge spectrum.

### B1–B2: spectral weight from Euclidean time (no analytic continuation)

For a single flavour, take Π_TT(Q) along Euclidean time at zero spatial momentum (the existing real-Q engine) on 33 Q values, Q = 2πn/64, n = 0…32. Fourier transform to the lattice time correlator C(τ). For τ ≥ 2 the contact and low-order local terms drop out, so C(τ) = ∫ρ(E) e^{−Eτ} dE: positive weight ρ ≥ 0 means C(τ) has one sign and its Hankel matrices are positive semidefinite. Even τ only (a two-step transfer matrix removes any (−1)^τ lattice partners).

- **Control:** a Hodge-coupled Dirac–Kähler flavour (m 0.1), known negative-norm (GC115: Weyl coefficient −56).
- **Test:** spinor flavours 0.1 (× and + polarisations), 0.2 and 0.3 (×).

| | Prediction | Prior |
|---|---|---|
| S2 | Quadrature gate: C(τ) for τ ≤ 20 changes ≤ 1% between 32 and 64 Q points; Π(Q) at five Q changes ≤ 0.5% from L 20 to L 24 (spinor 0.1) | high |
| B1 | **Control works:** the Hodge flavour's C(τ) has the opposite sign to the spinor flavour's for even τ in 4–20 | moderate |
| B2 | **Positive weight:** for every spinor flavour and both polarisations, C(τ) keeps one sign for even τ in 4–20, and the 4 × 4 Hankel matrix [C(4 + 2i + 2j)] has no eigenvalue below −1e-3 of its largest | moderate–high |

### B3: both polarisations at nonzero momentum, residues

Balanced design A (six flavours). Spatial momentum k = 0.5μ along [100] and [111]; both TT polarisations; Euclidean Q/μ ∈ {0, 0.35, 0.75, 1.0, 1.5}. Subtracted kernel Δ(Q, k) = Π(Q, k) − Π(0, 0). Fit in Q² (degree 4, as GC114/118) and continue to Q² = −ω².

| | Prediction | Prior |
|---|---|---|
| B3a | **Graviton pole:** Δ has a zero at ω = c k with \|c − 1\| ≤ 3% in all four direction–polarisation channels | moderate–high |
| B3b | **Right-sign residue:** at that zero dΔ/d(ω²) has the sign of the k → 0 graviton (positive norm) | high |
| B3c | **No other zero** of Δ for real ω below 1.8μ in any channel | high |

### Frozen reading (Part B)

- **S2, B1, B2, B3 pass.** The spinor + PV tensor sector is ghost-free below the PV threshold: positive spectral weight (shown without continuation), a graviton with the right residue on the light cone in both polarisations at nonzero momentum, and no other pole below the matter threshold. Negative-norm states exist only in the PV sector at ≥ 8μ, as for any PV regulator. That is the claim the paper can then make.
- **B1 fails.** The Euclidean-time test does not tell positive from negative norm on this lattice; B2 is then unreadable and the paper's ghost statement stays as it is.
- **B2 fails** (with B1 passing). The spinor lattice fermion has negative weight somewhere in the window: the paper must not claim ghost-free.
- **B3 fails.** Report which channel; a wrong-sign residue or an extra zero is a ghost in that channel.

## Method details

- **Engines.** `exgc116.resp` (real momenta, V_R spinor term); Hodge control with `spin=False`. Fourier transform and Hankel test in a new scorer. No new physics code is needed for Part A.
- **Separate recompute.** A second script that refits from raw records by a different route: Chebyshev fits and numpy roots for B3, a direct sum (not FFT) for C(τ), least-squares PV weights, and m_g from the invariants written out by hand. Shared dependencies: the raw records and the response engine.
- **Records.** One JSON per job, as GC118. Platform recorded.

## Budget

Measured per-job times from GC116/118 records (cloud, one core): L 20, 21 s (Q = 0) / 40 s (Q ≠ 0); costs scale as L⁴.

| Block | Jobs | core-h |
|---|---|---|
| A, s = 1/2, L 28: 4 Q = 0 + 5 Q ≠ 0 jobs per mass, 7 masses | 63 | 2.1 |
| A, s = 1/2 gate, L 32: Π(0) and F(0), 7 masses | 14 | 0.8 |
| A, s = 1/√2, L 24: Π(0) and F(0), 7 masses | 14 | 0.25 |
| B1–B2: 5 series × 33 Q, L 20; gate 5 Q at L 24 | 170 | 1.95 |
| B3: 6 flavours × 2 directions × 2 polarisations × 6 Q, L 20 | 144 | 1.6 |
| **Total** | 405 | **≈ 6.7** |

Requested caps (with margin for parallel load): **Part A 4 core-h** (in-run stop 3.8), **Part B 4 core-h** (stop 3.8). Memory is small (chunked sums), so the cloud container's 4 workers or the PC's 8 both work; the cloud keeps everything in one place and finishes in about 2 hours of wall time.

## What this means for the mechanism goal

This is consolidation, not a new mechanism step. It decides whether the CVM's induced tensor sector is a healthy massless graviton in the continuum limit (Part A) and free of ghosts below the regulator (Part B). Both are conditions for saying "counting a vacuum gives gravity", rather than "gives static gravity plus a tensor sector with caveats". If both pass, the natural next step back toward the mechanism is dynamics: a propagating tensor wave and back reaction in a counted vacuum. It is not yet planned.

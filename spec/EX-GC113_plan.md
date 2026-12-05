# EX-GC113 plan — the gauge identity for pure-gauge shear, and a vacuum with STr M⁴ = 0

2026-12-05 | EXPLORATORY | Claude | Richard closed GC110–GC112 at 14:54 UTC and said: "The review of 112 is there with suggested next steps. Make your best judgement on what to use and go ahead with the plan." That is the go-ahead. No cap was named, so the default **2 core-h** applies, with an in-run stop at 1.9. Our construction; not LaViolette's Model G and not Chain Theory.

## What I took from Codex's GC112 review, and what I changed

Codex proposed a full-metric gauge check: test the Hessian H(q) against pure-gauge perturbations h = ∂ξ, in all four gauge directions, and account for the flat background and the uniform response. I follow that, with two judgements.

**1. Which gauge directions are clean tests.** A covariant action Γ[g] with a flat background whose first variation (tadpole) is T^{μν} = τ δ^{μν} (forced by hypercubic symmetry) obeys an exact identity for our exponential probes g = exp(s e).
- For a **transverse** gauge vector (ξ ⊥ q, so ∂·ξ = 0, e = q ⊗ ξ + ξ ⊗ q is traceless), the full unsubtracted response must vanish at every q: Π(q, e_gauge) = 0. The tadpole drops out because the trace of the second-order gauge term averages to τ⟨(∂·ξ)²⟩ = 0. These three "vector" gauge directions are the clean test.
- For the **longitudinal** gauge vector (ξ ∥ q), the response is fixed by τ and couples only to the metric trace. It is reported, not scored.
- The derivation goes in the note. It is checked numerically on the continuum linearised Einstein–Hilbert (Fierz–Pauli) form as part of S1.

So each vector gauge mode splits into two numbers that covariance requires to be zero:
- **r₀ = Π(0, e_g) / (K_TT μ²)**, the uniform (zero-momentum) part in units of the matter scale. Here r₀ = −(m_g/μ)², where m_g is a graviton-mass-like scale.
- **r₂ = [Π(q, e_g) − Π(0, e_g)] / q² / K_TT**, the gauge mode's stiffness relative to the physical tensor stiffness.

**2. What the development check shows (discarded, 0.4 core-h).**
- **r₂ is already tiny.** For spectrum A at μ = 0.2 (L = 16, q = 0.01, axial vector mode e_xy with q ∥ x), K_gauge = −9.4e-8 against K× = 3.13e-4, so r₂ = −3e-4. The two-derivative induced action is gauge invariant in this channel to 3 parts in 10⁴.
- **r₀ is not.** The uniform shear response U of spectrum A (μ, 3μ; boson √5 μ) gives r₀ ≈ −20 at μ = 0.1 and 0.05: a mass-like scale m_g ≈ 4.4μ that does not shrink relative to the matter masses. Codex flagged this term in the GC111 review (125× the gradient term at q = 0.02). It is the gauge breaking.
- **The likely cause is STr M⁴ ≠ 0.** A's vacuum energy has a lattice-regulated logarithmic divergence ∝ STr M⁴ = 32 μ⁴. A regulator-dependent finite part ∝ STr M⁴ need not be covariant, and it would give U ∝ μ⁴ and r₀ constant, as seen.
- **A spectrum with STr 1 = STr M² = STr M⁴ = 0 removes it.** Spectrum C: fermions μ, 2μ, 3μ (+1 each), a complex boson √(7/3) μ (−2) and a real boson √(28/3) μ (−1).
- **C's uniform shear (unit-norm e_xy, mapped grid a = 0.9):**

| μ (L) | U | r₀ |
|---|---|---|
| 0.2 (16) | −3.47e-6 | −1.98 |
| 0.1 (20; 24 agrees to 0.25%) | −9.8e-8 | −0.89 |
| 0.05 (24 → 28: 4.56 → 4.62, extrapolated ~4.64) | −2.3e-9 | −0.34 |

  - r₀ uses C's continuum K_TT = STr(M² ln M²)/(48π²) μ² = 0.0010958 μ², from Codex's GC108 formula with STr M² ln M² = 0.5191.
  - So m_g/μ falls as about μ^0.65 instead of staying at 4.4, and U falls as about μ^5.4 instead of μ^3.8.

Codex suggested checking the diagnostic on Y1. Y1 is a staggered 3+1 complex with its own fields, so it does not share this engine's probes. I check the diagnostic instead on the continuum Fierz–Pauli form, which has the same normalisation and must give r₀ = r₂ = 0 exactly. Lorentzian poles are left for after this, as Codex suggested.

## Method

- **Engine unchanged.** `exgc108.respEw`, Whitney rule, mapped grid a = 0.9, centre placement.
- **Gauge tensors** for momentum q and gauge vector ξ: e_μν = s_μ C_μ ξ_ν + s_ν C_ν ξ_μ, normalised to unit norm. Here s_μ = 2 sin(q_μ/2) and C_μ = Π_{λ≠μ} cos(q_λ/2). These are the cube-averaged symmetric gradient of a vertex displacement, which is the cube-constant metric change a lattice diffeomorphism makes. Index 3 is Euclidean time.
  - **ax_v:** q ∥ x, ξ = ŷ (vector).
  - **ax_l:** q ∥ x, ξ = x̂ (longitudinal, reported).
  - **mix_v1:** q ∥ (x + t)/√2, ξ = ŷ (vector).
  - **mix_v2:** q ∥ (x + t)/√2, ξ = (x̂ − t̂)/√2 (vector).
- **Physical channels for normalisation:**
  - uniform invariants (Π_xx, Π_xx+yy, Π_xy);
  - temporal invariants at q along t, which give axial K₊ and K×;
  - the lapse at q along x (K_N).
  Π(0, e_g) for each gauge tensor comes from the uniform invariants. For ax_v and mix_v2 it is also computed directly, as a check.
- **Runs, in priority order** (|q| = 0.01 unless stated):
  1. C at μ = 0.1, L = 20: everything.
  2. A at μ = 0.1, L = 20: the four gauge tensors. Uniform, temporal and lapse responses are taken from GC112's records, and the shared fermion masses (0.1, 0.3) are recomputed as a reproduction check.
  3. C at μ = 0.2, L = 16: everything.
  4. C at μ = 0.05: uniform invariants at L = 24 and 28.
  5. C at μ = 0.1, L = 24: uniform, temporal and ax_v (grid check).
  6. C at μ = 0.1, L = 20: temporal and the vector gauge tensors at q = 0.02 (q-sensitivity, reported).
- **Files.** `src/exgc113.py` (run), `src/exgc113_score.py`, `src/exgc113_recompute.py`. The recompute rebuilds r₀ and r₂ with weights solved afresh from STr Mᵏ = 0, uses the J-formula for the uniform contractions, and evaluates the continuum Fierz–Pauli check independently.

## Scored predictions

| | Prediction | Role |
|---|---|---|
| S1 | **Sound.** (a) The recomputed A flavours (m = 0.1, 0.3; L = 20) reproduce GC112's uniform and temporal records to ≤ 1e-12. (b) Imaginary parts ≤ 1e-12. (c) The continuum Fierz–Pauli form with these gauge tensors gives exactly zero for every vector gauge mode, and ¼ q² for a unit TT mode. (d) The direct Π(0, e) matches the invariant reconstruction to ≤ 1e-10 (relative). (e) For C at μ = 0.1, L = 20 → 24: U, K₊ and the ax_v secant agree within 1% (K₊ and U), or within 0.002 K₊ absolute (the ax_v secant, which should be near zero). | soundness and grid |
| P1 | **The two-derivative action is gauge invariant (vector modes).** \|r₂\| ≤ 0.01 for ax_v, mix_v1 and mix_v2, for A and C at μ = 0.1, and for C at μ = 0.2. | the lattice induced action is covariant at O(q²) |
| P2 | **STr M⁴ = 0 removes the uniform gauge breaking.** \|r₀(C)\| at μ = 0.1 ≤ 0.1 \|r₀(A)\|. \|r₀(C)\| falls from μ = 0.2 → 0.1 → 0.05, with \|r₀(C, μ = 0.05)\| ≤ 0.5. \|r₀(A)\| at μ = 0.1 stays ≥ 10. | the gauge breaking is the STr M⁴ vacuum term |
| P3 | **C is still healthy gravity.** At μ = 0.1 (L = 20, q = 0.01 secant): K₊, K× and K_N are positive; K₊ and K× are within 10% of C's continuum K_TT; 2K₊/K_N is between 0.235 and 0.265. | the third cancellation does not spoil one G |

**Priors:**
- S1: high.
- P1: high for the axial mode (seen in development for A at μ = 0.2), moderate for the mixed time–space modes and for C.
- P2: high for the r₀ values, since development already measured U. The new content is the production reproduction and A's comparison at the same grid.
- P3: moderate. C's stiffness cancels about 7 times more than A's, so the grid demand is higher.

**Reported, not scored:**
- the longitudinal mode ax_l against the tadpole prediction (τ measured from the trace uniform response);
- the q = 0.02 sensitivity;
- K×/K₊ for C.

## Frozen interpretation

- **P1 and P2 pass.** The lattice induced action passes the vector gauge identity at two-derivative order. The only gauge breaking was a uniform shear term set by STr M⁴, which a vacuum with STr 1 = STr M² = STr M⁴ = 0 removes as μ → 0.
  - With P3 passing, spectrum C becomes the reference vacuum. Next: the Lorentzian check (two positive-residue tensor poles on the matter light cone), as Codex outlined.
- **P1 fails.** The two-derivative action itself breaks gauge invariance in the failing modes. Report which modes, and how it scales between μ = 0.2 and 0.1.
- **P2 fails.** The uniform breaking is not (only) the STr M⁴ term. Report r₀ for both spectra.
- **P3 fails with P1 and P2 passing.** Gauge invariance is restored, but C's stiffness at μ = 0.1 is off; read it as grid or lattice size, not settled.
- **S1 fails.** Fix before reading.

## Budget

Measured costs under 4-way load: about 12 s per q-response at L = 16, 30 s at L = 20, 63 s at L = 24 and 116 s at L = 28. Uniform responses cost about half.

| Run | Cost |
|---|---|
| 1 | 5 flavours × (6 uniform + 9 q-responses), about 0.45 core-h |
| 2 | 3 × 4 gauge, plus a reproduction (2 × 4), about 0.17 core-h |
| 3 | about 0.18 core-h |
| 4 | 5 × 3 × (30 + 58) s, about 0.37 core-h |
| 5 | 5 × (3 × 30 + 4 × 63) s, about 0.48 core-h |
| 6 | 5 × 6 × 30 s, about 0.25 core-h |
| **Total** | about 1.9 core-h |

- **Cap 2 core-h**, with an in-run stop at 1.9. Runs go in priority order, so if the stop is hit, run 6 (and then run 5) is reported missing and unscored.
- Development so far: about 0.4 core-h.

## Limits

- Euclidean only. Centre placement only.
- Mixing between the longitudinal mode and the trace is not scored.
- Spectrum C's bosons are put in by hand, like A's.
- The continuum K_TT for C uses Codex's GC108 heat-kernel formula, not recomputed here.

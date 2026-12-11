# EX-GC136 plan: a spinor vacuum on a 2D random substrate. Do frames and spin connection read off the geometry give the right fermion, and does the random substrate give the universal vacuum response where a labelled lattice does not?

2026-12-11 | EXPLORATORY | Claude | PI go-ahead in words 02:14 UTC ("go ahead with the exploration", after Claude proposed a 2D random spinor prototype). Default cap **2 core-h**, cloud, in-run stop 1.85. Estimated ~1.2 core-h. Forecasts are frozen with this commit, before any production record. Counted-Vacuum Model (CVM), our construction.

## Why

GC135 showed that a regular counted lattice gives stable gravity only as a continuum approximation. A random substrate built from intrinsic distances is relabelling-invariant (GC133), so it cannot have GC135's growing modes. The vacuum fields that give healthy (ghost-free) gravity are spinor-coupled fermions (GC115–118). A spinor needs a local frame and a spin connection, which a regular lattice supplies through its axes and a random substrate does not.

This prototype builds that piece in 2D, where both benchmarks have exact answers, before any 4D build.

## Construction (`src/exgc136.py`)

- **Points, links, weights.** Sites are the random points. Links are the Delaunay edges. Weights come from the Voronoi dual: l*_ij = l_ij (cot α + cot β)/2 (the dual edge length), and A_i is the Voronoi area.
- **Frame and connection.**
  - Each site gets a tangent frame (any choice).
  - n_ij is the unit tangent at i towards j, written in i's frame.
  - U_ij = exp(−iθ_ij σ₃/2), where θ_ij is the angle of j's frame after Levi-Civita transport to i.
  - On the sphere, edges are lifted to spinors with a Z₂ fix, so that every triangle's holonomy is exp(−iΩ/2) (Ω = its solid angle). The sphere's spin structure is unique.
- **Operator.**
  - (Mψ)_i = Σ_j (l*_ij/2)(σ·n_ij) U_ij ψ_j, which is anti-Hermitian; D = A⁻¹M.
  - Wilson term (Wψ)_i = Σ_j (r l*_ij/2)(ψ_i − U_ij ψ_j), with r = 1. It is intrinsic (built from cotangent weights) and annihilates a covariantly constant spinor.
- **Tori.** Flat R²/BZ². Frames are global, or random with exact vertex-lifted gauge transformations. The spin structure is set by signs on wrapping links. Strain: B = L diag(e^ε, e^−ε) at fixed area, with the same fractional points re-triangulated by Delaunay in the strained metric (GC133's intrinsic rule).
- **Vacuum functional.** F = Σ_f c_f ln|det(M + W + m_f A)| with:
  - a physical massless Wilson–Dirac fermion (c = 1);
  - Pauli–Villars partners m = 0.6 (c = −1.8) and 0.9 (c = 0.8), so Σc = Σc m² = 0.

## Development (done before this commit; disclosed, including scored-type numbers seen)

- **Identities.** M is anti-Hermitian (≤ 5e-16). Random frames vs smooth frames give the same sphere spectrum to 2e-14 (edge lifts with the Z₂ fix). Random frames on a torus change ln det by exactly 0 (vertex lifts). Changing the torus spin structure AA → PA changes the massless ln det by 0.346, so the spin structure matters, as it should.
- **Free spectrum, random torus** (L 16, one sample): the lowest 8 singular values are 0.703–0.710 × 2π/L (continuum antiperiodic 0.707, ×8); the next 8 are 1.535–1.566 (continuum 1.581).
- **Sphere spectrum, seen in development** (seeds 1–2, N 400 / 1600 / 6400). With the Wilson term, the lowest singular values are 1 (×4), 2 (×8), 3 (×12) to 0.5% / 0.3% / 0.05%: the exact Dirac spectrum on the unit sphere. Without it (naive), there are many spurious near-zero modes: 28 below 0.42 at N 400 and 28 below 0.24 at N 1600. **So the sphere forecasts below are confirmations on fresh seeds and new N, not blind.**
- **Torus noise** (`src/exgc136_dev.py`, `dev/dev_noise.json`; L 24, 8 samples, ε = 0.05, which is below every scored strain). The per-sample spread of ΔF is 0.70 for the physical flavour alone and 0.073 PV-balanced (a 10× cancellation of the re-triangulation roughness). The balanced mean is 0.049 ± 0.026 against a universal value of 0.008. That is 1.6σ, and I note it as a risk for T1.

## Benchmarks (exact)

- **Sphere:** the Dirac operator on the unit sphere has eigenvalues ±(n+1), each with multiplicity 2(n+1). So the singular values are 1 (×4), 2 (×8), 3 (×12).
- **Torus:** for one massless Dirac fermion (central charge c = 1), antiperiodic in both directions, ln Z = ln|θ₃(τ)/η(τ)|² (θ₃ is a Jacobi theta function, η the Dedekind eta function). With τ = i e^{−2ε}, the universal change from the square torus is Δ(0.15) = 0.07083 and Δ(0.3) = 0.27395, the same for ±ε.
  - Extensive (area) terms do not depend on strain on an isotropic substrate, so the random substrate should give Δ alone.
  - A labelled lattice (square grid with one diagonal, fixed connectivity) has a strain-dependent extensive term, so its deviation from Δ should grow with area.

## Production

| Part | What | Size |
|---|---|---|
| Sphere | Wilson (r = 1) and naive; lowest 40 singular values (sparse shift-invert) | N 1000, 4000, 16000; 4 samples each; seeds 136000+ |
| Torus random | F at ε = 0, ±0.15, ±0.3; same points for all ε | L 24 and 32, 400 samples each; seeds 136100000+ |
| Torus regular | same, square grid + diagonal | L 24, 32 (deterministic) |
| Gates | sphere frame gauge (one N 1000 sample); torus random-frame gauge and free spectrum (sample 0, L 24) | |

### Gates

| | Check | Pass if |
|---|---|---|
| G1 | anti-Hermiticity of M; sphere random-vs-smooth frame spectra; torus random-frame ln det | ≤ 1e-12; ≤ 1e-9; ≤ 1e-9 |
| G2 | random torus free spectrum (sample 0, L 24) | lowest 8 singular values within 3% of 0.7071 × 2π/L |

### Forecasts (frozen)

| | Prediction | Pass if | Confidence |
|---|---|---|---|
| S1 | **frames and spin connection give the right fermion** (Wilson) | the lowest 24 sphere singular values, sorted, match 1 (×4), 2 (×8), 3 (×12) with mean \|σ/σ_exact − 1\| ≤ 1% at every N | high (seen in development) |
| S2 | **and converge** | that mean error at N 16000 ≤ 0.5 × its value at N 1000 (mean over samples) | high |
| S3 | **doublers persist without a Wilson term on a random substrate** | naive: ≥ 8 singular values below 0.5 at every N (exact: none) | high (seen) |
| T1 | **the random substrate gives the universal shape response** | for L 24 and 32 and \|ε\| = 0.15, 0.3: the mean of ΔF over ±ε and samples matches Δ within 3 SE. If SE > 0.03 at a point, that point is unresolved | moderate (development 1.6σ high at ε = 0.05) |
| T2 | **a labelled lattice does not** (strain-dependent extensive term) | regular grid, ε = ±0.3 mean: d(L) = ΔF − Δ satisfies \|d(32)\|/\|d(24)\| in [1.4, 2.2] (area ratio 1.78) and \|d(32)\| ≥ 5 × SE_random(32, 0.3) | moderate |

**Reported, not scored:** the asymmetry ΔF(+ε) − ΔF(−ε); the per-sample spread against ε and L; the physical-flavour-only mean; the regular grid at each ε.

## What each outcome would mean

- **S1–S3 and T1 pass, T2 pass:** a spinor vacuum on a random substrate, with frame and connection read only from the geometry, is the right fermion. Its vacuum response is the universal one, and only the labelled lattice adds a lattice term. That is the 2D proof of principle for the 4D build (paper open question 4). Doublers still need a Wilson-type term, so the 4D build needs one too: an intrinsic, Laplacian-type term built from the geometry.
- **T1 fails with a deviation that grows with L:** re-triangulation (Delaunay flips under strain) leaves a mean extensive term that the PV balance does not cancel. The random substrate would then need a smoother rule (for example, PV partners sharing the same flips with more conditions, or a weighted Delaunay).
- **S1 fails:** the construction of frame and connection is wrong, and nothing downstream can be trusted.

## Recompute

`src/exgc136_recompute.py` will:

- use sparse LU (SuperLU) log-determinants instead of dense `slogdet`, on rebuilt operators for a 10% subsample of the torus records, and dense SVD of the sphere operator at N 1000;
- compute the universal values by an independent product formula (numpy, q-series) instead of mpmath's theta and eta;
- use bootstrap and trimmed statistics for T1/T2.

Shared: the operator construction in `exgc136.py`.

## Files

`src/exgc136.py`, `src/exgc136_dev.py`, `results/EX-GC136/dev/`. Driver, scorer and recompute will be committed before production.

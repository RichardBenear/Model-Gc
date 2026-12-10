# EX-GC135 plan: real-time gravity in the CVM. Does GC132's slow growth persist at short wavelengths, and is the graviton a light-speed wave at every frequency below pair threshold?

2026-12-10 | EXPLORATORY | Claude | PI request 22:27 UTC ("Now we need to move to the full dynamics testing"); PI picked "Real-time test + random-substrate desk" on the decision card at 22:49 UTC. **Not run.** Needs the PI's go-ahead and a cap: requested **9 core-h**, cloud, 4 workers, in-run stop 8.6. Estimated ~8.3 core-h. Forecasts are frozen with this commit, before any production record. Counted-Vacuum Model (CVM), our construction.

## Summary first

GC132 measured the CVM's dynamics only at low frequency, through the O(p²) kernel, at k = 0.1μ (μ = the lightest vacuum mass). It found GR's waves, with Newton's G, at light speed. It also found that the would-be constraint sectors (Newtonian and shift) carry slowly growing modes: v ≈ 1 ± 0.18i at s = 1, so the growth rate is about 0.18 c k, and it falls ∝ s (s = mass × lattice spacing).

That number alone does not say whether the regular counted lattice is a usable substrate in real time. It depends on what the growth does at **shorter wavelengths, up to the vacuum's own mass scale**. The paper's open question "full dynamics" asks exactly this: how the vacuum responds to a source that changes in time, at every frequency, and not only the slow limit.

This study:

1. Builds the CVM vacuum's response at **real frequency**, as an exact analytic continuation of the same lattice sums (done; see Stage 0).
2. Measures, at k = 0.5μ and k = μ (s = 1), the graviton's speed and coupling and the growing modes' speed and growth rate.
3. Records a desk argument for why a random (Poisson) substrate built with intrinsic rules cannot have these growing modes at all. This is the paper's "key test", answered at the level of symmetry.

## Stage 0 (desk and development; done before this commit)

### 0a. Real-frequency engine (`src/exgc135.py`)

`respBc` is `exgc117.respB` (Whitney Hodge, mapped grid a = 0.9, GC126 consistent spinor vertex) with two exact changes:

- **Analytic adjoints.** Every adjoint X†(p) of a momentum-dependent block is replaced by its analytic continuation conj(X(conj p))ᵀ. The loop integrand is then analytic in the external momentum q.
- **Symmetric routing.** The transfer-t piece is integrated over loop momenta p − t/2. This is a contour shift of a periodic analytic integrand. With Euclidean frequency Q = −iω, the propagator poles then stay off the integration contour until ω reaches the pair threshold 2μ. So below threshold the plain quadrature **is** the real-frequency response. The q-independent seagull piece stays on the unshifted grid.

Development checks (L 8, m 0.3, 8 tensors; `python src/exgc135.py dev`):

| check | result |
|---|---|
| unshifted `respBc` vs `respB` at real q | 4.1e-15 relative |
| shifted vs unshifted at real q (quadrature only) | 1.1e-4 at L 8 |
| analyticity: mean over an 8-point circle in complex Q vs centre value | 3.5e-15 relative |
| cost | 14.1 s vs 13.1 s for `respB` (the conjugate pass costs little at L 8) |

**Convergence probe** (`src/exgc135_probe.py`, `_unidev.py`, `_probecmp.py`; records in `results/EX-GC135/dev/`). One complex point at k = μ = 0.1, Q = −ik + 0.18k, 6 tensors, m 0.1 and 0.6, L 12/16/20, uniform term subtracted:

- Per flavour, the change against L 20 is 3.2% (L 12) and 0.36% (L 16). It is identical for both masses, so it is a mass-independent lattice piece that cancels under STr 1 = 0.
- The balanced difference (m 0.1 − m 0.6) changes by 1.9e-3 (L 12) and 1.7e-4 (L 16) against L 20. That is about an 11× drop per 4 sites, so the L 20 error is roughly 2e-5.
- Cost under 4-worker load (6 tensors): 60 s (L 12), 188 s (L 16), 445 s (L 20).

No mode, residue or PV-balanced quantity was computed in development.

### 0b. Why the short-wavelength growth decides viability (desk)

In the CVM, 1/G comes from the vacuum masses (Sakharov), so μ is of order the Planck mass (GC118/124 stiffnesses), and s = μa is roughly the lattice spacing in Planck lengths. GC132 gives a growth rate Γ ≈ 0.18 s c k at k = 0.1μ.

- **If Γ/k stays near 0.1–0.2 s up to k ≈ μ**, the fastest growth is about 0.1 s × (Planck frequency, ~10⁴³ s⁻¹). Surviving 13.8 Gyr (~10⁶¹ Planck times) would need s ≲ 10⁻⁶⁰. The regular counted lattice would then work only as a continuum approximation, never as Planck-scale discreteness.
- **If the growth switches off** at some k* well below μ, the requirement relaxes to Γ(k*) × (age) < 1.

So the measured Γ(k) at k ~ μ is what this study must supply. Any perturbation seeds a linear instability, including vacuum fluctuations, even though matter couples to these modes only weakly (GC132: ∝ √ρ_g).

### 0c. Random substrate: why the growing modes cannot arise there (desk)

1. GC133 (Stage A exact to 1e-12; Stages D/E in 2+1D/4D Hodge): on a number = volume Poisson substrate built intrinsically (Delaunay in the metric, exact distances), a relabelling maps a sample onto one with identical distances and statistics. Every vacuum cost is therefore unchanged **sample by sample**. So the gauge identity holds exactly: ρ_g = 0.
2. GC132 Stage 0: the constraint sectors split only by C√ρ_g. With ρ_g = 0 there is no split, so no extra modes and no growth, at every order in p, for each sample.
3. The ensemble is statistically O(4)-invariant (Euclidean Poisson). At O(p²) the only relabelling-invariant, rotation-invariant quadratic form in h is linearised Einstein–Hilbert plus a volume (Λ) term (Fierz–Pauli uniqueness). Number = volume removes Λ (GC121). So the mean kernel is exactly linearised GR at low frequency: light-speed waves, a lapse that is a pure constraint, and one G.

**What this does not settle** (stated plainly):

- (i) Real time comes from continuing the *mean* Euclidean kernel. A Lorentzian random substrate (causal-set-like) is a different object and is not covered.
- (ii) The sample-to-sample disorder has zero mean and is relabelling-invariant, but it is not translation-invariant. It acts as a random medium for waves (scattering). Its size relative to G needs the 4D random spinor build (paper open question 4).
- (iii) Spinor fermions on a random substrate need a spin connection from simplex frames (also open question 4).

So for the random substrate, the "key test" of the paper reduces to building that substrate. Nothing is run for it here.

## Stage A (this request): the real-frequency kernel at s = 1

**Vacuum.** GC118/124/132 design A at s = 1: physical μ, 2μ, 3μ with μ = 0.1; PV 4μ, 5μ, 6μ, weights from STr M⁰ = M² = M⁴ = 0 (as `exgc132_score.weights`). Same 8 tensors and 15 block pairs as GC132 (scalar {tt, tx, xx, (yy+zz)/√2}, vector {ty, xy}, TT {(yy−zz)/√2}, {yz}). The uniform term is subtracted:

- at L 20, from GC132's committed uniform records;
- at L 16, from three new invariant jobs per flavour.

**Momentum.** p = (k, 0, 0, Q) in the x–t plane. Per k, a circle in complex Q centred on the light cone at real frequency ω = k (Q₀ = −ik), radius R = 0.35k, M = 8 points Q_j = Q₀ + R e^{iθ_j}, θ_j = 2π(j + ½)/8. The exact time reflection with real coefficients gives K(−conj Q) = T conj(K(Q)) T, with T = diag of the tensors' t-parity. This maps θ ↔ π − θ, so 4 evaluations (j = 0, 1, 4, 5) give all 8. The circle's largest real frequency is 1.35k ≤ 1.35μ, below the 2μ threshold.

| | k | L | circle evaluations |
|---|---|---|---|
| A1 | μ (0.1) | 20 | 4 × 6 flavours |
| A2 | μ | 16 | 4 × 6 (grid gate) |
| A3 | 0.5μ (0.05) | 16 | 4 × 6 |

**Readout.** For each k, each balanced kernel component is Taylor-interpolated from the 8 circle values (FFT, degree 7). The GC132 Stage 0 projection is applied unchanged, with u = Q/k and form = K(k, uk)/k²: transverse basis, conserved sources S1, S2, V, P, C. Then:

- **Roots** of det K_phys in the S, V, P and C blocks inside |Q − Q₀| < 0.9R. They are counted by the argument principle on the interpolant (4096-point contour) and located by Newton from a 7 × 7 start grid. Speeds are v = iu (GC132 convention).
- **TT coupling:** G_rad(k) = |TT residue of T·G·T| / (2 |static S1 amplitude of GC132's s = 1 kernel|), the mean of P and C. GC132's k → 0 value is 1.026.
- **Growth rate** of every extra scalar/vector mode: Γ/(ck) = |Im v|.

### Gates

| | Check | Pass if |
|---|---|---|
| G1a | `respBc` (unshifted) at GC132's real momentum `ax`, m 0.1, L 20 vs GC132's committed record | ≤ 1e-9 relative |
| G1b | mirror identity K(−conj Q) = T conj(K(Q)) T: one extra point (θ₂, m 0.1, L 16, k = μ) vs the mirror of θ₁ | ≤ 1e-9 relative |
| G1c | analyticity (Cauchy mean, L 8) | ≤ 1e-10 (development: 3.5e-15) |
| G2 | grid at k = μ: L 16 vs L 20 | every scored number changes by ≤ 1/3 of its tolerance (speeds 0.0033, Im v of extra modes 0.03, TT coupling 0.0067) |
| G3 | interpolation: degree-7 vs least-squares degree-5 interpolant from the same 8 points | root shifts ≤ 1/3 of the tolerances above |

If G2 fails for a quantity at k = μ, that quantity is scored "unresolved" at both k (A3 has no L 20 run; its grid error is taken to be no larger than A1–A2's, since its poles sit farther from the contour). If G3 fails at a k, that k's mode predictions are unresolved.

### Forecasts (frozen)

| | Prediction | Pass if | Confidence |
|---|---|---|---|
| T1 | **graviton on the light cone at finite frequency.** Only O(4)-breaking lattice terms ~ (ka)² can move it; the PV form factor is covariant | both TT polarisations, both k: \|Re v − 1\| ≤ 0.01 and \|Im v\| ≤ 1e-3 | high |
| T2 | **radiation carries the same G at every frequency below threshold** (covariant form factor: on-shell p² = 0 at every k) | \|G_rad(k)/1.026 − 1\| ≤ 0.02 at both k | moderate |
| X1 | **growth persists up to the mass scale** | at both k the circle holds 4 scalar and 2 vector extra roots (as GC132), each complex with \|Im v\| in [0.09, 0.30] (the circle reaches 0.315) | moderate (~55%) |
| X2 | **extra modes stay near light speed** | Re v of each extra root in [0.85, 1.15] | moderate |

Why X1 is forecast this way: the relabelling defect is lattice-scale physics. Its share of the kernel should not change much between p = 0.1μ and μ, where the physical form factor varies by O(1) at most. The alternative (growth fading by k = μ) would show up as fewer extra roots in the circle or |Im v| < 0.09.

**Reported, not scored:**

- Γ/(ck) against k from GC132 (k → 0) and the two new points;
- the physical-unit consequence (0b);
- the real-frequency TT dispersion v_TT(k);
- the scalar and vector amplitudes at the real-frequency points on the circle (θ = 90°/270° lie on real ω);
- a time-domain sketch only if the modes are real. If they are complex, the mode table says what it would show, as in GC132.

## What each outcome would mean for the mechanism goal

- **T1, T2 pass:** in real time, the counted vacuum gives a graviton that is a light-speed wave carrying Newton's G at every frequency up to the vacuum's pair threshold, not just in the slow limit.
- **X1 pass (growth persists to k ~ μ):** on a regular counted lattice, GR's constraint sectors are unstable at the vacuum's own (near-Planck) scale, at rate ~0.1 s × Planck frequency. A regular lattice is then viable only as a continuum approximation (s → 0). Real Planck-scale discreteness needs relabelling invariance, which 0c shows a random intrinsic substrate has exactly. In mechanism terms: **stable, causal gravity needs a substrate with no labels**, not just a fine one.
- **X1 fails because the growth fades by k = μ:** the regular lattice's problem is confined to long wavelengths with Γ ≤ 0.18 s c k. It is then a bounded, slow artefact, and the regular lattice stays a candidate if s is small (a few orders below Planck spacing, set by Γ(k*)).

## Outlined only (separate go-ahead each)

- **Above threshold (ω > 2μ):** real-frequency response with residue terms for the crossed poles. This would cover absorption of radiation by pair creation and the graviton's stability against it.
- **s = 1/2 at L 28:** ~4× cost per job. It checks Γ ∝ s at k = μ.
- **4D random spinor substrate** (paper open question 4): the build that turns 0c into a measured result, including the disorder's size.

## Cost

8 tensors at L 20 ≈ 590 s per job and at L 16 ≈ 250 s (development timings × 8/6), under 4-worker load.

| Part | Jobs | core-h |
|---|---|---|
| Phase 0: G1a (1 × L 20), G1b (1 × L 16), uniform L 16 (18 small) | 20 | 0.35 |
| A1: k = μ, L 20 | 24 | 3.93 |
| A2: k = μ, L 16 | 24 | 1.67 |
| A3: k = 0.5μ, L 16 | 24 | 1.67 |
| **Total** | ×1.1 for load | **≈ 8.3** |

Jobs are resumable at the record level, run largest first, with `run_in_background` and a long timeout. Thread variables are set before numpy is imported. In-run stop 8.6 (study total, including Phase 0).

## Recompute

`src/exgc135_recompute.py` will read only the raw records. It will:

- rebuild the balanced kernel with least-squares PV weights;
- interpolate by a barycentric rational (AAA-type) fit instead of a Taylor FFT;
- find roots of the bordered (Lagrange-multiplier) quadratic-in-u problem by argument principle plus secant iteration;
- take residues by contour of the bordered amplitude.

Every scored number must agree with the scorer to 1e-6 (speeds 1e-6 absolute). Shared dependencies: the raw records, GC132's L 20 uniform records and static S1 amplitude.

## Files

`src/exgc135.py` (engine + dev), `src/exgc135_probe.py`, `src/exgc135_unidev.py`, `src/exgc135_probecmp.py`, `results/EX-GC135/dev/` (probe records, `probe_summary.json`). Driver, scorer and recompute will be committed before any production record.

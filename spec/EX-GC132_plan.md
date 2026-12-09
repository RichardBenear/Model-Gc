# EX-GC132 plan — dynamic gravity in the CVM: do changes travel at light speed, and does radiation carry Newton's G?

2026-12-09 | EXPLORATORY | Claude | PI request 17:55 UTC ("we should probably move on to the dynamic gravity part"). **Not run.** Needs the PI's go-ahead and a cap: requested **8 core-h**, cloud, 4 workers, in-run stop 7.6. Estimated ~7 core-h. Forecasts frozen with this commit, before any run. Counted-Vacuum Model (CVM), our construction.

## Summary first

Every CVM test so far has been static, plus the tensor light cone (GC124/126). This study asks what happens when a source **changes**: does the change in the clock field N and in the tensor field arrive at light speed, does an oscillating mass pair radiate GR's quadrupole power with the same G that sets Newton's pull, and does anything else (a "breathing" scalar wave, a dipole wave, a runaway) get radiated?

**A desk result (Stage 0) shapes the design and is worth stating first.**

- The CVM vacuum is a 4D Euclidean lattice on which time is counted exactly like space (GC104 onward). So the low-frequency dynamics follow, by rotating time into space, from the same O(p²) response kernel that the static tests measured. A dynamic test therefore adds information only through quantities the static tests did not combine. Stage 0 identifies which ones.
- In GR, N and the other non-wave parts of the metric are **constraints**: they have no dynamics of their own. In the 4D picture this is the gauge identity (relabelling invariance). A lapse with its own time stiffness (GC102's finding for the older Hodge sea) is exactly a gauge-identity violation.
- **The new finding:** GR's constraint structure is fragile. In the scalar and vector sectors the light cone is a fourfold (scalar) or twofold (vector) degenerate root whose residues cancel. Stage 0 added small random non-covariant terms with the lattice's exact symmetries to the Einstein–Hilbert (EH) kernel. The degenerate roots then split into extra modes near the light cone, with speeds 1 ± C√ρ_g, where ρ_g is the gauge-identity residual. The median C is 0.94 for scalar and 0.69 for vector. In 55–58% of trials the split is a complex pair, which means a slowly growing mode. The tensor (TT) waves are untouched, because the exact t ↔ x symmetry pins them to the light cone.
- **How much matter feels those modes:** for an energy-density source (slow matter), the weight of the extra modes is about ρ_g (linear), so it is small. The net "breathing" (monopole) radiation is also ∝ ρ_g.

So the dynamic question becomes concrete: **how big is the CVM's real gauge-identity residual at small momentum, does it shrink toward the continuum (s → 0), and are the resulting scalar/vector modes stable (real speeds) or weakly unstable (complex)?** That decides whether "N responds instantly, like GR's constraint" holds at finite lattice spacing or only in the continuum limit. In mechanism terms: **causal, GR-like dynamics needs the vacuum to be relabelling-invariant**, and this study measures how close the counted vacuum gets.

## What Stage 0 established (done, seconds, `src/exgc132_stage0.py`)

Setup: Euclidean momentum p = (k, 0, 0, Q) in the x–t plane, and Lorentzian continuation u = Q/k = −iv, where v = ω/k is the speed. Conserved local sources are k² × transverse tensors:

- S1: energy density (T_tt with its conservation partners);
- S2: transverse pressure (T_yy + T_zz), the "breathing" source;
- V: momentum density T_ty;
- P, C: the two TT stresses.

We compute the response amplitude f(u) = O·G_phys(u)·T, restricted to the transverse (physical) subspace. Its poles are the modes, found from the determinant polynomial of each symmetry block. Their residues come from contour integrals. Records: `results/EX-GC132/stage0.json`, `stage0_genericity.json` and `stage0_weights.json` (`python src/exgc132_stage0.py [generic|weights]`).

| Kernel | Result |
|---|---|
| EH | gauge identity 7e-17. Only TT poles, at v = ±1. G_rad/G_N = 1 exactly. Scalar and vector responses have no poles, only local contact terms (growth ≤ u², i.e. polynomial in k², Q²) |
| Nordström (scalar gravity, control) | breathing source S2 radiates: light-cone residue 1. No TT radiation. **The measures tell scalar gravity from GR.** |
| EH + lapse time stiffness ε = ±1e-2, 1e-3 | scalar block splits: speeds 1.05 ± 0.095i, 0.89 (ε = 1e-2); 1.025 ± 0.044i, 0.95 (1e-3). TT and vector unchanged |
| EH + random symmetric non-covariant O(p²) terms (40 draws × 3 sizes, exact y ↔ z, reflections and x ↔ t) | splitting Δv = C√ρ_g. Scalar: C median 0.94 (10–90%: 0.45–1.61), complex 58%. Vector: C 0.69 (0.27–1.20), complex 55%. TT: 0 (2e-15) |
| Same, mode weights (6 draws) | energy-density source S1: extra-mode weight 0.13–5.2 ρ_g (net real-pole weight up to 3.5 ρ_g). Pressure source S2: individual residues O(0.4–5) that cancel to ~0.3 ρ_g net. Vector: weight ~√ρ_g, net ≤ 2.2 ρ_g (`stage0_weights.json`) |

**Why a knot pair is not simulated here.** At linear order a body enters only through its conserved T_μν. GC95/96 showed that a knot's active, passive and inertial charges agree, so a knot pair is a conserved quadrupole source like any other. A real-time knot simulation would need the vacuum kernel replaced by a local field equation, which would be GR put in by hand. That is not a CVM test.

## Stage A (this request): the CVM's dynamic kernel

**Vacuum.** As GC118/GC124 design A: three physical spinor-coupled fermions (μ, 2μ, 3μ) and three spinor-coupled Pauli–Villars (PV) partners (4μ, 5μ, 6μ) with STr M⁰ = M² = M⁴ = 0. Engine: `exgc117.respB` (Whitney Hodge, mapped grid a 0.9, V_R spinor term with GC126's consistent vertex). Two scales:

- s = 1: μ = 0.1, L 20;
- s = 1/2: μ = 0.05, L 28.

**Kernel.** At p = q t̂ (time axis) and p = q (x̂ + t̂)/√2, with q = 0.1 μ s. We compute the 8-tensor, 15-pair block subset:

- scalar block {tt, tx, xx, yy+zz};
- vector block {ty, xy};
- TT {yy−zz}, {yz}.

The other blocks are zero or copies by the exact y, z reflections and y ↔ z. The uniform term is subtracted:

- at s = 1, from three invariant jobs (xx, xxyy, xy at Q = 0);
- at s = 1/2, from GC124's L 28 uniform records.

The x-axis kernel is the t-axis kernel relabelled (exact x ↔ t symmetry), so two momenta give the full O(p²) kernel in the x–t plane: K_AB = α k² + β Q² + γ kQ.

**Readout.** The Stage 0 code is applied unchanged to the measured kernel, with the projected (conserved-source) response. Also:

- ρ_g, the gauge-identity residual (Stage 0 definition: max over the 4 gauge vectors and both momenta of |K g|/(|K| |g|));
- ε_N, the lapse time stiffness = (Q² coefficient of K_tt,tt)/(k² coefficient of K_tt,tt). It is 0 in EH, and by x ↔ t symmetry equals a longitudinal gauge defect;
- G_rad/G_N = |TT residue of T·G·T| / (2 |static S1 amplitude|), the mean of the P and C polarisations. It is 1 in EH. This is "radiated quadrupole power ÷ GR's formula with Newton's G", per mode;
- all mode speeds v_j and the extra-mode weights for S1, S2, V.

### Gates

| | Check | Pass if |
|---|---|---|
| G0 | Stage 0 controls (committed) | EH: only TT poles at v = 1, G ratio 1; Nordström: S2 light-cone pole, no TT. **Already pass.** |
| G1 | engine identities, m 0.1, L 20 | (a) explicit x-axis job = relabelled t-axis job ≤ 1e-9 rel; (b) uniform matrix from 3 invariants = direct uniform job ≤ 1e-9 rel; (c) TT speed in the x–t plane = 1 to 1e-6 |
| G2 | finite momentum, s = 1 | axis kernel at 2q vs q changes ρ_g, ε_N, G_rad/G_N each by ≤ 1/3 of their tolerance below |
| G3 | grid, s = 1 | axis kernel at L 24 vs L 20, same criterion |

If G2 or G3 fails, the affected predictions are scored "unresolved", not pass or fail. GC124's L 28 → 32 check (5e-6 on the balanced TT stiffness) is cited for s = 1/2.

### Forecasts (frozen)

| | Prediction | Pass if | Confidence |
|---|---|---|---|
| D1 | **radiation carries Newton's G** (quadrupole power = GR formula with the static G) | \|G_rad/G_N − 1\| ≤ 0.05 (s = 1), ≤ 0.03 (s = 1/2) | high (GC118/124 one-G 0.2447/0.2490) |
| D2 | **N is a constraint** (no lapse time stiffness) | \|ε_N\| ≤ 0.05 (s = 1), ≤ 0.02 (s = 1/2) | moderate |
| D3 | **relabelling defect small and shrinking** | ρ_g ≤ 0.02 at s = 1/2, and ρ_g(1/2) < ρ_g(1) | moderate (GC113: L 24 residual 0.53%) |
| D4 | **extra scalar/vector modes as Stage 0 predicts** | scalar split Δv_S within [0.45, 1.61] √ρ_g, vector Δv_V within [0.27, 1.20] √ρ_g, at each s | moderate (80% bands) |
| D5 | **matter barely couples to them; no breathing or dipole radiation** | extra-mode weight for S1 ≤ 6 ρ_g; net real-pole weights for S2 and V each ≤ 6 ρ_g (normalised to the TT residue) | moderate |
| D6 | **toward the continuum** | Δv_S(1/2) < Δv_S(1) | moderate |

**Not forecast (reported plainly):** whether the extra modes are real (stable, slightly sub- or superluminal) or a complex pair (growing, rate Im v × k). Stage 0 gives roughly even odds. If they are complex, we report the e-folding time in wave periods at s = 1 and 1/2, and its trend.

**Reported, not scored:**

- GC124-style 2K₊/K_N from the same data;
- the full 10 × 10 response without projection: the would-be gauge (relabelling) modes, their speeds and their coupling. These are read only if their stiffness is resolved above the G2/G3 changes, since GC127 Stage 2c found the pure-gauge cost ≤ 0.16% of TT;
- **time-domain illustration** (seconds): the retarded tidal field of a switched-on quadrupole (two masses pushed apart by a strut over time τ) and of an oscillating pair, at distance r along two directions. It is built mode by mode from the fitted kernel, assuming spatial isotropy (GC124: [111] tensor speed 0.995). It shows when the change arrives and how much arrives early.

### Cost

Measured at L 12 (cloud, one process): one block-subset job = 38.4 s and a single-tensor job = 4.5 s; cost ∝ L⁴.

| Part | Jobs | core-h |
|---|---|---|
| s = 1, L 20 | 6 flavours × (axis q, diag q, axis 2q) + uniform invariants | 1.6 |
| G1 | 2 jobs | 0.13 |
| G3 | 6 × (axis q, L 24) + uniform invariants | 1.3 |
| s = 1/2, L 28 | 6 × (axis q, diag q) | 3.8 |
| **Total** | ×1.1 for parallel load | **≈ 7.4** |

Phase 1 (s = 1 with all gates) runs first, about 3 core-h. Phase 2 (s = 1/2) follows only if G1 passes. Jobs are resumable at the record level. Long jobs run with `run_in_background` and a long timeout (GC130/131 lessons), and thread variables are set before numpy is imported (GC129 lesson).

### Recompute

`src/exgc132_recompute.py` will read only the raw records. It will use:

- a different pole finder (companion matrix of the quadratic eigenproblem K(u) = A + B u + C u², linearised, instead of FFT-sampled determinants);
- residues by partial fractions instead of contour integrals;
- G ratios from the explicit EH-normalised formula.

All scored numbers must agree to 1e-6 relative (poles 1e-6 absolute).

## What each outcome would mean for the mechanism goal

- **D1–D3, D5 pass, modes real:** the counted vacuum gives GR's dynamics at low frequency. Changes travel at light speed, radiation carries Newton's G, N is a constraint, and the only finite-spacing artefact is a weakly coupled pair of near-light-speed scalar/vector modes that close up as s → 0. Causality is then emergent: it holds to the extent that the vacuum is relabelling-invariant.
- **Modes complex (growing):** at finite spacing the Newtonian sector is weakly unstable. The growth rate ∝ √ρ_g sets a minimum requirement on how relabelling-invariant the substrate must be. This would point toward GC128's random (Poisson) substrate, which removed regular-lattice terms by symmetry, rather than a regular lattice.
- **D2/D3 fail (large or non-shrinking defect):** the static one-G agreement hid a dynamic inconsistency. The 4D counted vacuum would then not give GR dynamics, even though it gives GR statics.

## Outlined only (separate go-ahead each)

- **Stage B, real-time ticks.** Is counting time exactly like space needed? We would build an anisotropic version of the vacuum, with tick spacing a/ξ for ξ = 2, 4, → ∞ (a Hamiltonian, continuous-time lattice), and repeat D1–D6. GC102–106 found that space-only seas without PV give superluminal, anisotropic gravity. PV cancellation may cure this as s → 0, which would mean gravity's dynamics need only the vacuum's mass-scale physics, not a symmetric spacetime lattice. This needs a new engine (about a day's build). The forecast would be frozen in its own plan.
- **Stage C, nonlinear.** Does a gravitational wave's own energy gravitate (GR's cubic vertex)? This would use the GC129 planar nonlinear spinor engine. It is costly (GC129 took ~5 core-h for statics).

## Parked (PI, 2026-12-09)

The small negative frame-rotation term of GC130/131, which shrinks ∝ s^1.5, might have cosmological implications. It is kept in mind and not pursued here.

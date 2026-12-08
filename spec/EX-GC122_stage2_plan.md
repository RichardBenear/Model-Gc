# EX-GC122 Stage 2 plan: the counted fermion vacuum as the only gravity on 2+1 causal triangulations

2026-12-07 | EXPLORATORY, plan (not run) | Claude | Richard: "I think we should go right to 2 and try that" (00:15 UTC, skipping Stage 1c). CVM, our construction. Needs a go-ahead and a compute cap before any production run.

## Summary

- **Question.** Take Stage 1b's 2+1 causal triangulation ensemble and delete the gravity action (k₀ = 0). The only weight left is the counted CVM matter vacuum: fermions plus Pauli–Villars (PV) partners, built from cell counts alone. Does that vacuum set the stiffness of the geometry by an amount calibrated beforehand, and does a point mass's deficit follow that stiffness?
- **Development work done before this plan** (cloud, about 0.95 core-h, not scored; scripts `src/exgc122s2_dev_*.py`, outputs `results/EX-GC122/stage2/dev/`). It changed the design in three ways:
  1. **The fermion vacuum is cheap and native to unlabelled cells.** It is a counted Dirac–Kähler operator whose Hodge weights are just "tetrahedra at this vertex" and "tetrahedra around this edge". Its exact log-determinant takes about 0.3 s per mass at N₃ = 8,000. Its weight is positive, so there is no sign problem.
  2. **At the cutoff it barely acts.** Per Pachner move, the vacuum shifts k₀ by only −0.003 to −0.014 per flavour, with the wrong sign. The continuum Sakharov value is +0.04 to +0.14. So the induced G cannot be calibrated as a k₀ shift.
  3. **At large scale it acts strongly.** On whole configurations, the PV-balanced log-determinant varies by only 0.84 (s.d.), and it tracks the volume-profile kinetic term K with coefficient −0.027 ± 0.007 per flavour. That is the *stiffening* sign, about 10× the continuum size, and opposite to the Euclidean conformal-factor sign. This is one chain with correlated samples, so it is a hint, not a result.
- **k₀ = 0 is still an extended universe.** A short development run (6,000 sweeps, 8k) shows the blob plus stalk at k₀ = 0, as at k₀ = 2 and 4. So with no gravity action at all, CDT's counting already supplies an entropic G (Stage 1b: 8πG_eff = 5.23 at k₀ = 4). Stage 2 therefore tests **additivity**: 1/G_eff(vacuum on) = 1/G_eff(vacuum off) + 1/G_ind, with G_ind calibrated first.
- **Cost.** Because the whole-configuration spread is small, exact dynamics only needs a determinant every ~50 sweeps (delayed acceptance), and reweighting gives a second, separate path. Estimate: **about 33 core-h on the PI's PC** (8 workers, ~5 h wall). Requested cap **40**, in-run stop **38**.

## Drift check (core goal: the mechanism of gravity)

- **On goal.** This is the first CVM test in which the geometry itself fluctuates and nothing but counted matter and counted cells sets its stiffness. If additivity holds with a separately calibrated G_ind, the counted vacuum *is* a source of gravitational stiffness on an unlabelled substrate, not only on a fixed lattice (GC108–121).
- **What it cannot show.** Stage 1b's paper argument stands: a fixed-T, lapse-1 ensemble does not impose the Hamiltonian constraint, so δ = 8πGM is not expected. The deficit is forecast to stay linear response at about 0.3–0.4 of GR (B4). The mechanism-relevant deficit question is B2: does "mass removes cells" follow G_eff when matter changes G_eff? If it does not, the route to δ = 8πGM is the constraint (locally causal triangulations, `spec/EX-GC122_constraint_design.md`), not more Stage 2.
- **2+1 has no Newtonian force and no gravitons.**

## Ingredients

**Geometry.** The Stage 1b engine (`src/exgc122b_nb.py`, gates C1/C2 passed) at T = 64, N₃ = 8,000, ε = 0.002, k₃ tuned, **k₀ = 0**. Every tetrahedron is regular (α = 1), so number = volume and the lapse is 1 (GC121/122 design).

**Fermion vacuum** (`src/exgc122s2_dk.py`).
- Cochains on vertices, edges, faces and tetrahedra; d is the signed incidence matrix (pure counting).
- Circumcentric Hodge stars of regular tetrahedra: ⋆₀(v) = n_v V/4, ⋆₁(e) = q_e × 0.0589, ⋆₂ and ⋆₃ constant. n_v and q_e are the numbers of tetrahedra at v and around e.
- F(m) = ½ ln det(m² + Δ_DK) = ln det(m² + L₁) + ln det(m² + L₃) (sparse LU). The weight is exp(N_f · STr F).
- **Spectrum (frozen):** physical m = 0.2, PV 0.5 and 1.0, weights +1, −1.28, +0.28. These give STr 1 = STr m² = 0, which are the two conditions that remove the cutoff dependence in 3D (Λ³ and Λ).
- **Deviation from the brief, flagged.** These are Dirac–Kähler (Hodge-coupled) fermions, not GC116's spinor-coupled ones.
  - In 3D, Dirac–Kähler's curvature coefficient equals that of four 2-component spinors: −2R/3 either way.
  - The ghost that forced spinors in GC115–117 came from the 4D Weyl² term, which does not enter the 3D G term.
  - A spinor operator on CDT needs a frame and a spin structure on every configuration. That is a multi-session build, kept as a later check.

**Point mass.** Stage 1b's counted coupling, weight e^(−M_c Σ_t n(v_t)), on a marked worldline. Two values: M_c = 0 and M_c = 0.2/10.75 (1b's largest point inside its linear range). M_plan = M_c ⟨n(v_t)⟩ at M_c = 0, per arm, as in 1b. Deficits δ₁, δ₂ (primary), δ₃ are defined as in 1b.

**G from the volume profile.** Stage 1b's method (`src/exgc122b_geff.py`, fixed-volume mode projected out) gives 1/Γ, then 8πG = Γ√3/(8 dt) and the GR slope 8πG/dt.

## Phases

**Phase 1: calibration and the vacuum-off arms** (no N_f needed).
- **E arm (k₀ = 0, vacuum off).** 6 independent replicas × 2 M values. Each replica has its own base state and seed; nothing is shared (Stage 1b's B0 lesson). Each job runs 2×10⁴ preparation sweeps, 10⁴ equilibration and 5×10⁴ measurement sweeps.
- **R arm (Regge k₀ = 4, vacuum off).** 4 replicas × 2 M values, same schedule. This tests "deficit follows G" with no fermions, and links to Stage 1b.
- **Calibration** (on the E arm's M = 0 jobs, every 200 sweeps: 250 configurations per job, 1,500 total). Compute F at the three masses, then regress STr F on (N₃, N₀, K, 1). Here K = Σ_t (ΔN₂)²/(N₂ + N₂′) over bulk slices (N₂ ≥ 5% of the peak). The errors use a replica jackknife, not per-sample errors.
  - The coefficient c_K gives the induced shift Δ(1/Γ) = −N_f c_K.
  - The same samples are the reweighting path for B5.
- **UV check.** 300 accepted single moves on E-arm M = 0 states, exact ΔSTr F, regressed on ΔN₃ and ΔN₀. This gives k₀_ind (move level).

**Phase 2: vacuum-on arm F** (k₀ = 0 + N_f flavours). It runs only if A2 is resolved.
- **N_f rule (frozen).** N_f = 0.5 · (1/Γ_E) / |c_K|, rounded to 0.25. That predicts a ±50% change in 1/Γ. It is reduced if needed so that N_f · s.d.(STr F) ≤ 1.2, which keeps acceptance and reweighting efficient.
- **Sampler: delayed acceptance.**
  - Run B = 50 sweeps of the k₀ = 0 engine (a reversible kernel K^B, particle included).
  - Then accept the whole block with min(1, exp(N_f ΔSTr F)), restoring the saved state on rejection.
  - This targets the exact weight. The surrogate carries no gravity action.
- **Schedule.** 6 replicas × 2 M values. Each starts from its own fresh k₀ = 0 base (2×10⁴ sweeps), then runs 10⁴ equilibration and 5×10⁴ measurement sweeps of the composite chain.
- **In-run gate.** If block acceptance is below 15% after equilibration, the F arm stops and the B forecasts are reported unresolved.

## Frozen forecasts

**Phase 1:**

| | Forecast | Basis |
|---|---|---|
| A1 | Move-level k₀_ind/N_f < 0 and \|k₀_ind/N_f\| < 0.02 | dev: −0.003 to −0.014 on three other spectra |
| A2 | **c_K < 0: the vacuum stiffens the geometry.** Resolved if \|c_K/SE\| ≥ 3; otherwise Phase 2 is not run | dev hint −0.027 ± 0.007 (one chain); the Euclidean continuum sign is the opposite |
| A3 | \|c_K\| is more than 3× the continuum Sakharov value 0.00424 · (√3/4)/dt per flavour | dev ≈ 10× (reading only) |

**Phase 2** (with the N_f rule; all errors are replica-based, 95% t-intervals):

| | Forecast |
|---|---|
| B1 | **Additivity:** 1/Γ_F = 1/Γ_E − N_f c_K. Pass if within the 95% interval widened by 15% of the predicted shift |
| B2 | **Deficit follows G:** slope_F / slope_E = (1/Γ_E)/(1/Γ_F) (≈ 0.67 if A2 holds). The entropic-only alternative is 1. The verdict goes to whichever is inside the interval; neither or both is unresolved |
| B3 | **Same test by k₀ (no fermions):** slope_R / slope_E = (1/Γ_E)/(1/Γ_R) |
| B4 | **Not GR (the brief's headline):** slope_F / (8πG_eff,F/dt) < 0.5, as in 1b. Also reported against 8πG_ind alone, with 1/Γ_ind = −N_f c_K |
| B5 | **Sampler check (gate):** reweighting E-arm samples by exp(N_f STr F) reproduces the F arm's 1/Γ and δ₂ within errors. If it fails, B1–B4 are unreliable |

**Gates before production** (cloud, small; a pre-run note will freeze code and results):
- **D1 identities:** d∘d = 0; Σq_e = 6N₃; Σn_v = 4N₃; L_k symmetric; ½Σ_p ln det = ln det L₁ + ln det L₃ to 1e-9 relative. This passed in development, at 4k.
- **D2 delayed acceptance:** on a small complex (T = 8, N₃ ≈ 400, N_f = 1), the DA chain against the base chain reweighted, for ⟨N₀⟩, ⟨K⟩ and ⟨STr F⟩, within 2σ.
- **C1:** manifold and worldline validity every 5×10⁷ moves and at the end.

## Readings

- **A2 stiffening, B1 and B2 pass.** Counted matter on unlabelled cells adds gravitational stiffness by a separately calibrated amount, and mass removes cells in proportion to G. This is the strongest CVM support so far for "geometry's stiffness is the matter vacuum's". δ = 8πGM still waits on the constraint.
- **B1 passes, B2 fails (deficit unchanged).** The vacuum sets the stiffness, but the deficit is entropic and does not see G. Then the constraint route is next.
- **A2 has the loosening sign.** The Euclidean conformal-factor problem appears in the counted vacuum. CDT's causal entropy is then what keeps the geometry stable. Phase 2 still runs with the frozen rule, and the shift is predicted negative.
- **A2 unresolved.** No measurable induced stiffness at this size. Stop and report.

## Cost (measured in development; PC factor 1.7 from Stage 1b)

| Item | Jobs | core-h each | Total |
|---|---|---|---|
| E arm | 12 | 0.41 | 4.9 |
| R arm | 8 | 0.41 | 3.3 |
| Calibration determinants (250 per E job at M = 0, and the reweighting samples) | 12 | 0.13 | 1.5 |
| UV move check | 1 | 0.3 | 0.3 |
| F arm (delayed acceptance, B = 50; 1.0 core-h per job at the planned length, doubled to allow for ~50% block rejection) | 12 | 1.9 | 23 |
| **Total** | | | **≈ 33** |

- **Measured inputs:**
  - The engine runs at 6.9×10⁵ moves/s at 8k in the cloud with 3 jobs in parallel; 4.3×10⁵ is used for the PC under load.
  - The determinants at 8k take L₁ 0.22 s, L₃ 0.02 s, plus 0.09 s to build, per mass, in the cloud.
- **Gates D1/D2:** about 0.3 core-h in the cloud.
- **Requested cap: 40 core-h**, in-run stop 38. The stop sums busy-job time (completed plus running), not wall time × workers.
- **RAM.** Under 0.5 GB per job, so 8 jobs stay well under 13 GB.
- **Windows.** No multiprocessing Pool, because of the 1a2 hang and the 1b lost results. A plain scheduler launches each job as its own process (at most 8 at a time). Each job writes its own record, and the ledger is summed from the records.

## Development disclosure

- **Run before this plan:** about 0.95 core-h in the cloud, Linux, Python 3.13.18, numpy 2.5.3, scipy 1.18.1, numba 0.68.1. Its numbers above are development readings, not results.
  - 400 single moves at 4k and 200 at 8k, with exact ΔF at 5–6 masses.
  - 80 correlated configurations at 8k, k₀ = 0.
  - Short k₀ = 0, 2 and 4 runs.
  - Timings.
- **Not from independent states.** No forecast above is scored on these data. Phase 1 repeats every measurement on independent replicas.

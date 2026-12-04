# EX-GC103 plan — is the counted link stretch a light-speed wave? (the radiative candidate)

2026-12-04 | EXPLORATORY | Claude | Proposed in the thread (14:00 UTC) and approved: **PI go-ahead 2026-12-04 14:05 UTC ("go ahead with GC103 and close gc102"). Cap 0.5 core-h.** Our construction; not LaViolette's Model G and not Chain Theory.

## Why

GC102 found that N, the tick rate, has no wave below the matter pair threshold: it follows its sources instantly, like GR's constrained Newtonian part. GR's radiation lives elsewhere, in the transverse-traceless (TT) stretch of space: one direction stretches while another squeezes, with no change in volume.

The counted construction has a natural place for it. So far every link's proper length follows from N (h/N, 37B). Let the proper length depend on the link's direction instead: ℓ_i = h·a_i(x). GC101's geometric rule then fixes the coupling with no new choice:
- a Dirac–Kähler entry along direction i (from a cell to the cell one step up in i) carries lapse × (Hodge ratio)^(1/2) = 1/a_i, at lapse 1;
- the mass term carries no a.

So hops are weighted by one over the proper length they cross, which is "a proper derivative".

GC37A tried a vacuum-induced tensor mode on the Y1 lattice. It had the right sign, but its speed was 0.70–0.78 and its two polarisations were 2.7 times apart; only a Lorentz-symmetric cutoff (Pauli–Villars) fixed it. The question is whether the counted Dirac–Kähler vacuum behaves better.

## Mode and machinery

- **Mode:** the + polarisation of a wave travelling along x: a_y = e^{ε(x,t)/2}, a_z = e^{−ε(x,t)/2}, a_x = 1, N = 1. Then g_yy = 1 + ε and g_zz = 1 − ε to first order, a TT perturbation h_yy = −h_zz = ε with k along x.
- **Cell rates:** a transverse entry on a cell that extends along x uses the geometric mean of a at its two x-ends. This is GC90's rule G, applied to the exponent, so the exponent is averaged.
- **Machinery:** GC102's response sums on GC90's block route (axial dependence, all transverse momenta). For each axial mode j:
  - static E''(k) and Π(k) = E''/sd;
  - time stiffness κ_t(k) = Σ 2|A1|²/|Δ|³/sd;
  - dynamic E''(ω) at small ω (separate path).
- **Local normal ordering for the metric:** subtract the uniform vacuum at the local strain, Π_ren(k) = Π(k) − Π(0). Π(0) itself is a "graviton mass" from the lattice and is reported. In a covariant vacuum it vanishes, because √γ = a_xa_ya_z = 1 exactly for this mode.
- **Derived:** the static TT stiffness K_T (coefficient of k̂² in a quadratic fit of Π_ren over j = 1–3, as GC90) and the speed c_T = √(K_T/κ_t(0)).
- **The same run's N stiffness:** K_N, by GC102's code at the same (m, L), for the comparison T5.
- **Masses and boxes:** m = 0.2 and 0.5, L = 24 and 32, j = 0, 1, 2, 3, 4, 8.
- **Sanity check:** a uniform isotropic stretch a_i = a scales the massless hop spectrum by exactly 1/a.

## GR comparison (forecast numbers)

For an induced Einstein–Hilbert action L = R/(16πG):
- TT mode: (1/32πG)(ε̇² − (∇ε)²) for h_yy = −h_zz = ε, so speed 1;
- N mode: static energy density (∇f)²/(8πG), with f = ln N (GC102's Stage A: −2(∇f)²/16πG).

So one shared G gives a static stiffness ratio **K_T/K_N = 1/4**. (Checked symbolically before freezing: `src/exgc103_stageA.py` expands √−g R for g = diag(−1, 1, e^ε, e^−ε) to ½ε̇² − ½(∇ε)², speed 1, ratio 1/4 against GC102's −2(∇f)².)

## Scored predictions

| | Prediction | Role |
|---|---|---|
| T1 | sanity: uniform isotropic stretch scales the m = 0 spectrum by 1/a to ≤ 1e-12; κ_t from the ω-fit path agrees with the analytic sum within 1e-4 | sound |
| T2 | κ_t(k) > 0 and Π_ren(k) > 0 for every (m, L, j ≥ 1) | the stretch has normal inertia and normal stiffness: a candidate wave, unlike N's instant response |
| T3 | **c_T = √(K_T/κ_t(0)) = 1.00 ± 0.05 at m = 0.2 and 0.5, L = 32, with the L = 24 → 32 change < 2%** | light-speed waves (the main test) |
| T4 | at j = 1, L = 32, ω_T = √(Π_ren/κ_t) lies below the pair threshold 2m | a real wave, not a would-be mode inside the pair continuum (GC102's problem) |
| T5 | K_T/K_N = 0.25 ± 0.025 at both masses, L = 32 | one Newton constant for both the potential and the waves |

Reported, not scored: Π(0) (the lattice graviton mass before local normal ordering) relative to K_T·k̂² at j = 1.

## Frozen interpretation

- **T1–T5 pass.** The counted link stretch is a light-speed wave with the same G as the static potential: a radiative sector for the mechanism, with matter coupling fixed by GC101's rule. Next steps: the × polarisation (plaquette shear, which needs off-diagonal Hodge weights) and a radiating source checked against the quadrupole formula.
- **T3 fails (c_T ≠ 1).** As GC37A found on Y1: the counted DK vacuum does not by itself give light-speed tensor waves, and a Lorentz-symmetric regulator would be needed. The radiative sector stays open.
- **T5 fails while T3 passes.** Waves travel at light speed but with a different G from the potential. The induced action is not Einstein–Hilbert; report the ratio.
- **T2 fails.** The stretch is not a normal field (ghost or unstable); recheck the coupling before reading.

## Budget

Like GC102 (0.042 core-h): 2 m × 2 L × 6 j for the stretch, plus the N comparison from GC102's code. **Cap 0.5 core-h.**

## Limits

- + polarisation only; × needs a sheared cell complex, so polarisation equality (GC37A's second failure) is not tested here.
- Waves along a lattice axis only.
- One vacuum (counted DK sea); linear response; static lapse 1.
- The local normal ordering for the metric is assumed by analogy with GC86's N version.

## Implementation notes (before production, 2026-12-04)

- Code: `src/exgc103_stageA.py` (sympy, ran before the plan was frozen) and `src/exgc103.py` (imports GC90's `incidence_block`, `block_parts`, `assemble`, `eps2`, `TAUS` and GC87's `transverse`). The stretch enters only through the entry weights: an entry along y carries e^{−εc/2}, along z e^{+εc/2}, along x and the mass carry nothing. For an entry on a cell that extends along x, c is the mean of its two x-ends (rule G on the exponent). First and second ε-derivatives of the weights at ε = 0 give A1 and A2; Π, κ_t and the dynamic E''(ω) come from one eigen decomposition per transverse momentum, as GC102.
- **K_N for T5** is GC102's fitted static N stiffness at the same (m, L), read from `results/EX-GC102/EX-GC102_results.json` (same code path, same fit: quadratic in k̂² over j = 1–3). It is not recomputed.
- **Estimators:** Π_ren(j) = Π(j) − Π(j = 0); K_T = coefficient of k̂² in a quadratic fit of Π_ren over j = 1–3; c_T = √(K_T/κ_t(j = 0)); ω_T(j = 1) = √(Π_ren/κ_t) at j = 1; T1's fit path as GC102 (quadratic in ω² at ω = (0.01, 0.02, 0.04) × 2m). T1's sanity check uses L = 8, m = 0, weights divided by 1.3.
- **Development run (L = 16, m = 0.2; discarded):** sanity 7.1e-15. Π(j = 0, 1, 2) = −2.8398, −2.7800, −2.6106: the lattice "graviton mass" Π(0) is large and negative before local normal ordering. Π_ren = +0.060 (j = 1), +0.229 (j = 2), so Π_ren/k̂² ≈ 0.39 at both. κ_t = 0.0539, 0.0521, 0.0475; the fit path agrees to all printed digits. Unlike N (GC102), κ_t(0) does not need the mass: a uniform stretch is not proportional to H, so the massless sea already makes pairs.
- **Disclosed before production: T3, T4 and T5 are expected to fail.** The development numbers give c_T ≈ √(0.39/0.054) ≈ 2.7 (not 1), K_T/K_N ≈ 0.39/4.86 ≈ 0.08 (not 0.25), and ω_T(j = 1, L = 16) ≈ 1.07 against a pair threshold 2m = 0.4. If production confirms this, the frozen reading is "T3 fails": the counted DK vacuum does not by itself give light-speed tensor waves, as GC37A found on Y1. The bounds and the reading are not changed.
- Cost: about 0.3 cpu-s per job at L = 16; production (24 jobs, L = 24 and 32) is estimated at a few cpu-minutes.

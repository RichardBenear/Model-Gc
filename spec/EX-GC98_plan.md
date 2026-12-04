# EX-GC98 plan — can light be counted by the same rule as matter?

2026-12-04 | EXPLORATORY | Claude | Planned at the PI's request ("close 96 and 97 and go to the next plan", 02:27 UTC). **PI go-ahead 2026-12-04 02:32 UTC ("ok go ahead"), cap 0.5 core-h.** **PI CLOSED 2026-12-04 02:47 UTC (Richard: "close 98").** Our construction; not LaViolette's Model G and not Chain Theory.

## Why this study, and why it comes before the gauge-bound body

GC97 found that the counting rule R1 gives exactly GR's lapse weights for every first-order fermion term that touches one or two sites (hop, mass, link phase). R1 says a term's weight is the product of the tick rates of the sites it touches. GC97 suggested the next step: a body bound by a counted gauge field.

Writing that plan exposed a prior question. A gauge-bound body's binding energy sits largely in the **gauge field's own energy**: electric energy on links and magnetic energy on plaquettes. The same field is light, and light's coupling to N is what 37B fixed: speed N², bending factor 2.

The covariant (GR) weights of Maxwell's terms, for the metric −N²dt² + N⁻²dx² in d spatial dimensions with canonical E = Π, are:
- electric, H_E = ½ N^(d−1) E²;
- magnetic, H_B = ½ N^(5−d) B².

So in 3D both are N². Light speed² is the product of the two weights, N⁴, giving speed N² in any d.

Applied naively, R1 gives:
- the link term E² touches 2 sites → N²;
- the plaquette term B² touches 4 sites → N⁴.

That makes light speed² N⁶, so light speed is N³ and the bending factor is 3, not 2. If that holds, R1 cannot be the counting rule for light. A gauge-bound body's equivalence-principle test would then be testing a wrong light sector. This study settles light's counting rule first.

**Question:** is there a counting rule, of the same kind as R1, under which Maxwell light gets speed N² and GR's bending, while R1's fermion results are kept?

## Candidate rules (frozen)

- **R1 (sites touched):** each energy term is weighted by the product of the tick rates of all distinct sites it touches. So E² on link xy gets N_xN_y, and B² on a plaquette gets N_aN_bN_cN_d.
- **R2 (two-cell coincidence):** every energy term is a coincidence of exactly two elementary cell events. A cell's tick rate is the geometric mean of its sites' rates.
  - The E² link term is the link coinciding with itself: (√(N_xN_y))² = N_xN_y.
  - The B² plaquette term (a gauge-invariant unit) is the plaquette coinciding with itself: (N_aN_bN_cN_d)^(1/2).
  - For fermion terms, R2 coincides with R1 for hops (N_xN_y). For mass it gives N_x² rather than N_x, so R2 alone does not reproduce 89's mass weight. That is recorded as a known limit of R2, to be read with the results, not hidden.
- **C (covariant):** E² weight N^(d−1) at the link midpoint, B² weight N^(5−d) at the plaquette centre.

## Stage A — derivation (paper, plus a sympy check)

For d = 2 and 3, give each rule's E² and B² weights. Then give the implied light speed exponent k (speed ∝ N^k) and the bending factor, which equals k for a weak static lapse.

| rule | d = 2: E², B² | d = 3: E², B² | speed exponent k | bending factor (forecast) |
|---|---|---|---|---|
| C | N, N³ | N², N² | 2 | 2 (GR) |
| R1 | N², N⁴ | N², N⁴ | 3 | 3 |
| R2 | N², N² | N², N² | 2 | 2 |

**Forecast (scored, A1):** this table, derived symbolically. Also: R2 equals C exactly in d = 3, and in d = 2 it equals C up to a canonical rescaling (E → N^(1/2)E, B → N^(−1/2)B). Such a rescaling leaves the speed unchanged and changes only O(∇N) terms.

## Stage B — numerical light in a lapse field (2D TE Maxwell, cheap)

**Setup.**
- Yee lattice: E on links, B_z on plaquettes, leapfrog time stepping, spacing h = 0.25 and 0.125.
- Box 64 × 64 (physical), with absorbing sponge layers.
- Lapse: N = 1 − Φ, with Φ = A·exp(−r²/2σ²) (σ = 4, A = 0.02), plus a uniform-gradient control N = 1 + g y.
- Couplings: the same flat Maxwell, with E² and B² weighted by C, R1 or R2.

**Measurements.**
1. **Speed exponent.** Send a plane wave packet (carrier k₀ = 2, Gaussian envelope 6) along x through a region of uniform N = 1 ± 0.01, made by an adiabatic step. Measure the group speed by centroid tracking: k = d ln v / d ln N from the ± pair. Forecast: C 2.00, R1 3.00, R2 2.00 (± 0.05 at h = 0.125).
2. **Bending.** Send packets past the Gaussian well at impact parameters b = 6, 8 and 10. Measure the deflection angle from the outgoing centroid direction. Compare with the eikonal prediction for a speed exponent k: θ = k·∫∂_⊥Φ dl. That is, measure the ratio θ_measured/θ_Newton-like (k = 1). Forecast: C 2.0, R1 3.0, R2 2.0, each within 5% at h = 0.125.

**Scored predictions (B):**

| | Prediction | Role |
|---|---|---|
| B1 | checks: flat (N = 1) energy conserved ≤ 1e-6 relative over the run; ∇·E stays at its initial value ≤ 1e-12 (Gauss law); deflection changes by ≤ 5% between h = 0.25 and 0.125 | sound |
| B2 | speed exponent: C 2.00 ± 0.05, R1 3.00 ± 0.05, R2 2.00 ± 0.05 (h = 0.125) | Stage A's speeds |
| B3 | bending ratio: C and R2 2.0 ± 0.1, R1 3.0 ± 0.15 at all three b (h = 0.125) | the light sector's GR factor |

## Frozen interpretation

- **A1 and B2–B3 pass.** R1 (sites touched) cannot be the counting rule for light: it bends light by a factor of 3. A two-cell coincidence rule (R2) gives light GR's speed and bending. Matter's bilinear terms are counted by sites (GC97), and gauge energy by two-cell coincidences. The two rules agree on hops and disagree on one-site masses and multi-site terms, so there is no single rule yet.
  - The next step is to look for one rule covering both, for example "every term is a coincidence of exactly two cell events, with fermion fields carrying half a rate each". If found, the gauge-bound body test (GC97's suggestion) can then be run with weights fixed by that rule.
- **R2 fails B3** (bending ≠ 2). Two-cell coincidence is not enough for light either. Look again at the plaquette's event structure before any gauge-bound body.
- **C fails B2 or B3.** Instrument problem: the packet, sponge or eikonal comparison. Fix it before reading anything into the result.

## Budget

- Stage A: a few cpu-seconds.
- Stage B: 2D grids up to 512² sites, about 2000 leapfrog steps per run, 3 rules × (2 speed + 3 bending + 1 control) × 2 spacings, about 36 runs of a few seconds each. Well under 0.1 core-h.
- **Cap 0.5 core-h** requested.

## Limits

- 2D TE Maxwell only. 3D follows from Stage A (R2 = C exactly), but is not simulated.
- Weak static lapse and the eikonal comparison. The packets are a wave-optics check of the speed law, not a test of polarisation effects.
- This settles how light's own energy is counted. It does not yet give a single rule for matter and light, and it does not test a gauge-bound body.

## Implementation notes (before production, 2026-12-04)

- Code: `src/exgc98_stageA.py` (sympy: covariant weights derived from L = −¼√−g F², R1 and R2 weights, speed exponents) and `src/exgc98.py` (Stage B).
- **Yee lattice:** box [−32, 32]², nodes carry N, E_x and E_y on links, B on plaquettes; leapfrog with dt = 0.4h. Sponge: the outer 4 units, damping rate 3·s² (s = depth fraction), applied as a multiplicative factor to E and B.
- **Rule weights:**
  - C: E² weight = link-mean N; B² weight = (plaquette-mean N)³, which is d = 2's N^(d−1) and N^(5−d).
  - R1: N_aN_b; N_aN_bN_cN_d.
  - R2: N_aN_b; √(N_aN_bN_cN_d).
- **Packets:** E = curl(ψẑ), so the initial field is divergence-free; carrier k₀ = 2; Gaussian envelope σ = 6 in both directions (the plan's "envelope 6"); B is set half a step back.
- **Speed test:** the whole box has uniform N = 1 ± 0.01, instead of an adiabatic step into a uniform region. This is simpler and measures the same group speed. The packet uses its rule's impedance (E_y = √(w_B/w_E) B), and the centroid speed is fitted over t ∈ [4, 22]. k = ln(v₊/v₋)/ln(1.01/0.99).
- **Bending:**
  - The packet starts at x = −20, y = b, and runs to t = 38. The angle is v_y/v_x of the energy centroid, fitted while 8 ≤ x_c ≤ 18, minus the same quantity from a flat (A = 0) run.
  - θ_Newton is the k = 1 eikonal deflection −∫∂_y ln N dx, averaged over the packet's initial transverse energy profile exp(−(y − b)²/σ²). The packet (σ = 6) is wider than the well (4), so averaging is needed. At first order in A, the ratio to the exact profile-averaged eikonal is still k.
- **B1 checks:**
  - Gauss law is checked on interior nodes outside the sponge, because the sponge's scalar damping does not preserve ∇·E.
  - Flat energy is checked as the leapfrog-conserved E^n·E^n + B^{n−½}·B^{n+½}, with the sponge off, over t = 12.
- **Development runs (h = 0.25; discarded and re-run in production):** flat energy 3.8e-16; C speed exponent 2.018; bending ratio at b = 6 of 2.058 (C) and 3.113 (R1); interior ∇·E ≤ 6.5e-15.

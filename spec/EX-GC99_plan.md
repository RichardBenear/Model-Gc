# EX-GC99 plan — one counting rule for matter and light?

2026-12-04 | EXPLORATORY | Claude | PI go-ahead 2026-12-04 02:47 UTC (Richard: "close 98 and go ahead with the single rule"). Cap requested 0.2 core-h. Our construction; not LaViolette's Model G and not Chain Theory. **PI CLOSED 2026-12-04 03:00 UTC (Richard: "close 99 and plan the next test").**

## Why

GC97 found that matter's bilinear terms are counted by the sites they touch (R1: mass N, hop N_xN_y). GC98 found that light is not: R1 makes light travel as N³ and bend ×3, while the two-cell-coincidence rule R2 gives GR's N² and ×2. R2 in turn gives a fermion mass N² instead of N. So there is no single rule yet.

This study proposes one rule, U, states what it fixes and what it forbids, and tests the one new prediction it makes that we can check cheaply.

## The candidate rule U (frozen)

A term in the lattice energy is one counted event. Its weight is N^c with

**c = 1 + ℓ + d·(p − 1)**

- **1:** the event's own tick (the lapse).
- **ℓ:** the number of links (or dual links) whose coincidence the term needs. An on-site term has ℓ = 0; a hop, a link phase or a link energy has ℓ = 1. Each such coincidence crosses one proper link length h/N, giving one more factor N.
- **p:** the number of particle densities (bilinears) sharing the event. Each density beyond the first must share one proper cell volume (h/N)^d, giving N^d more.

Count normalisation, fixed per field type before applying U:
- fermions in half-density (count) variables, as in GC89 and GC97;
- the gauge field normalised so that its electric and magnetic energies are each one link coincidence (ℓ = 1, p = 1), which is canonical E → N^((3−d)/2) E. In 3D this is the plain field, so U = R2 = covariant there (GC98);
- a scalar's π² and mass terms are on-site (ℓ = 0), its gradient energy is one link (ℓ = 1).

Reading of U in words: lapse × (inverse proper link length per link crossed) × (inverse proper cell volume per extra density). For one-site and two-site fermion terms it reduces to R1 (GC97); for light it reduces to R2 in 3D (GC98).

**What is fitted and what is new.** The ℓ and p = 1 entries are fitted to GC97 and GC98. The new content is: (i) the d per extra density (multi-fermion contacts), and (ii) that U leaves no freedom for a second-order scalar. Item (i) gives the "contact must span a d-simplex" rule; item (ii) is tested numerically here.

## Stage A — catalogue (sympy)

Covariant weights in count variables for the metric −N²dt² + N⁻²dx² (d = 1, 2, 3), against U:

| term | covariant power | U power | match? (forecast) |
|---|---|---|---|
| fermion mass ψ̄ψ | 1 | 1 + 0 + 0 = 1 | yes |
| fermion hop | 2 | 1 + 1 + 0 = 2 | yes |
| fermion link phase | 2 | 2 | yes |
| 4-fermion contact | 1 + d | 1 + 0 + d = 1 + d | yes |
| 6-fermion contact | 1 + 2d | 1 + 2d | yes |
| gauge E² (count normalisation) | 2 | 2 | yes |
| gauge B² (count normalisation) | 2 | 2 | yes |
| KG scalar π², ∇φ², m²φ² | 1+d−2b, 3−d+2b, 1−d+2b (any canonical rescale φ → N^b φ) | 1, 2, 1 | **no b works** |

**Forecasts (scored):**
- **A1.** U equals the covariant power for every fermion and gauge term in the table, in d = 1, 2, 3.
- **A2.** For the second-order Klein–Gordon scalar, covariance requires (∇φ² power) − (m²φ² power) = 2 for every b, while U gives 1. So no normalisation makes U covariant for a second-order scalar. With U's weights, massless scalar waves travel as N^(3/2) (speed² = N^(1+2)) and bend by 3/2, not 2.
- **A3 (reading, not scored).** Under R1 a contact spread over s sites weighs N^s, so U's 4-fermion weight N^(1+d) needs a contact spread over a d-simplex (d + 1 sites): two sites in 1D (consistent with GC97's passing R1-nn contact), a triangle in 2D, a tetrahedron in 3D. A 6-fermion contact needs 2d + 1 sites.

Consequence if A2 holds: under a single counting rule, fundamental scalars must be first-order (Dirac–Kähler-like, as in GC90), or light-like scalar waves would bend by 3/2. Massive scalars at rest still redshift correctly (π² + mass = 2 under U), so the miss is in the kinetic sector.

## Stage B — numerical check of A2 (2D massless scalar, cheap)

**Setup.** Reuse GC98's geometry: box [−32, 32]², sponge outer 4 units, h = 0.25 and 0.125, dt = 0.4h, leapfrog. φ and π on nodes, gradient energy on links.
- H = ½ Σ_nodes w_π π² h² + ½ Σ_links w_g (Δφ/h)² h².
- **C (covariant, d = 2, b = 0):** w_π = N³ at the node, w_g = (link-mean N). Speed² N⁴.
- **U:** w_π = N at the node, w_g = N_xN_y on the link. Speed² N³.
- Lapse: N = 1 − A exp(−r²/2σ²), A = 0.02, σ = 4 (as GC98).

**Packet.** φ = env · cos(k₀(x − x₀)), k₀ = 2, Gaussian envelope σ = 6, π set for a forward-moving packet (π = −(c/w_π)∂_xφ, c = √(w_π w_g) at N = 1 or at the uniform N of the speed test).

**Measurements (as GC98).**
1. Speed exponent: uniform N = 1 ± 0.01, energy-centroid speed fitted over t ∈ [4, 22], k = ln(v₊/v₋)/ln(1.01/0.99).
2. Bending at b = 6, 8, 10: packet from x = −20, run to t = 38, angle v_y/v_x of the energy centroid over 8 ≤ x_c ≤ 18, minus the flat run; ratio to GC98's profile-averaged k = 1 eikonal θ_Newton.

**Scored predictions:**

| | Prediction | Role |
|---|---|---|
| B1 | flat (N = 1) leapfrog energy conserved ≤ 1e-6 relative with the sponge off; bending angle changes ≤ 5% from h = 0.25 to 0.125 | sound |
| B2 | speed exponent at h = 0.125: C 2.00 ± 0.05, U 1.50 ± 0.05 | A2's speed |
| B3 | bending ratio at h = 0.125, b = 6, 8, 10: C 2.0 ± 0.1, U 1.5 ± 0.1 | A2's bending |

## Frozen interpretation

- **A1–A2 and B1–B3 pass.** U is a single counting rule that covers every fermion term (mass, hop, link phase, contacts spread over a d-simplex) and light, and it forbids second-order scalars: a scalar counted by U bends light-like waves by 3/2. Next: test A3's simplex contact in a 2D or 3D solitary wave (a contact on fewer sites should break universal fall by a forecast amount), then the gauge-bound body with U's weights.
- **A1 fails.** U does not even reproduce the known terms; drop it.
- **A2 holds on paper but B2/B3 fail for C.** Instrument problem (as GC98); fix before reading.
- **B2/B3 fail for U only.** The paper count of U's scalar is wrong; recheck the derivation before any claim.

## Budget

Stage A: seconds. Stage B: 2 rules × (2 speed + 3 × 2 bending) × 2 spacings + 2 flat checks, cheaper per step than GC98's Maxwell (0.025 core-h). Expected ≤ 0.03 core-h. **Cap 0.2 core-h.**

## Limits

- U is partly fitted to GC97 and GC98; only A2 and A3 are new.
- The gauge count normalisation is a d-dependent canonical rescale (trivial in 3D); U does not derive it.
- Stage B checks the scalar sector in 2D only, weak static lapse, eikonal comparison.
- A3 is stated, not tested.
- This does not yet test a bound body or dynamics.

## Implementation notes (before production, 2026-12-04)

- Code: `src/exgc99_stageA.py` (sympy: covariant Maxwell from L = −¼√−g F², covariant KG with free rescale b, fermion powers from (1−d) + derivatives + Σ d/2, against U) and `src/exgc99.py` (Stage B; imports GC98's `well`, `theta_newton` and constants so the lapse and eikonal reference are identical).
- **Stage A ran before this note** (it is a derivation, seconds): A1 and A2 hold in d = 1, 2, 3. A caveat for reading A1: the fermion "covariant" powers come from the same scaling count (lapse, proper link length, half-density) that motivates U, so A1 is a consistency check, not an independent test. The gauge and scalar entries are derived from the action. In d = 1 the B² entry is formal (no plaquettes).
- **Stage B scheme:** φ and π on nodes, leapfrog (φ first, then π), dt = 0.4h, sponge as GC98 applied multiplicatively to φ and π. Packet π set at t = −dt/2 from the analytic time derivative of a translating Gaussian packet at speed c = N₀^k (k = 2 for C, 3/2 for U; c = 1 in the bending runs). This is not lattice-exact, so a small backward wave may be launched; it is the same for both rules.
- **Energy density** for the centroid: ½w_π π² on nodes plus link gradient energies split half to each end.
- **Flat check:** leapfrog invariant ½(π^(n−½)·π^(n+½) + |∇φ^n|²) with the sponge off, over t = 12.
- **Development run (h = 0.25, records not kept):** flat energy 2.5e-16; speed exponent C 2.070, U 1.553; bending ratio at b = 6 C 2.060, U 1.533. The h = 0.25 speed offset (+0.05–0.07) is larger than GC98's; B2 is scored at h = 0.125 as frozen.

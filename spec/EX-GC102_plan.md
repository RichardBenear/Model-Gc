# EX-GC102 plan — does the counted vacuum make N a field in time? (time stiffness and N-waves)

2026-12-04 | EXPLORATORY | Claude | Planned at the PI's request ("write up the vacuum stiffness test", 13:13 UTC). **PI go-ahead 2026-12-04 13:24 UTC ("close gc101 and run 102"), cap 0.5 core-h.** Our construction; not LaViolette's Model G and not Chain Theory. **PI CLOSED 2026-12-04 14:05 UTC (Richard: "go ahead with GC103 and close gc102").**

## Why

GC85–GC95 showed the static half of "matter slows N". Matter's energy falls when N falls. The counted vacuum resists bending N with a stiffness K > 0 (GC90: K_DK = 4.859 for the counted Dirac–Kähler sea, m = 0.2, L = 32). The balance gives 1 − N = Q/(4πK r), checked to about 1% for point sources and bound knots.

Nothing so far says how N behaves in time: whether a change in a source's N field spreads, how fast, or whether N can oscillate at all. GC37C assumed N-waves travel at speed 1. This study computes the vacuum's resistance to N changing in time, κ_t, alongside its resistance to N changing in space, which is the same calculation as GC90 with a frequency added.

## What GR says, and a correction to the earlier sketch

In the 3 + 1 Einstein–Hilbert action, put the counted metric family −N²dt² + N⁻²dx² with N = e^f and keep second order (sympy, recorded in Stage A). After integrating by parts it gives

L_EH ∝ −6 ḟ² − 2 (∇f)².

The spatial term has the normal sign: it is the static stiffness that gives Newtonian attraction. The time term has the opposite sign. So in GR this mode is not a wave. It is the constrained scalar sector, fixed instantaneously by the sources, and only tensor waves propagate.

The earlier chat sketch said the forecast would be "N-waves at light speed, because the counted vacuum is Lorentz invariant". That was wrong. GR does not give the N-mode a light-speed wave, and N does not couple to a Lorentz scalar: it couples to q = T⁰⁰ + Tⁱᵢ.

## What the counted lattice vacuum must give

In the lattice Hamiltonian, N(t, x) enters only through the weights; there are no Ṅ terms. That holds for count (half-density) variables because iχ†χ̇ carries no metric factor. Second-order time-dependent perturbation theory of the filled sea then gives, for each N mode of wavenumber k,

E₂(ω, k) = Σ_occ A2 + Σ_{occ h, empty p} 2|A1_hp|² Δ/(Δ² − ω²), with Δ = ε_h − ε_p < 0,

where A1 and A2 are the first and second N-derivatives of the one-body Hamiltonian (GC90's `block_derivs`). At ω = 0 this is GC90's static Π(k). Expanding in ω² gives the induced Lagrangian

L = ½ κ_t(k) ω² |N_k|² − ½ [Π(k) − Π(0)] |N_k|², with κ_t(k) = Σ 2|A1_hp|²/|Δ|³ ≥ 0.

Π(0) is removed by local normal ordering (GC86), which subtracts a c-number and does not touch κ_t.

So the counted vacuum gives N a time stiffness of the normal sign, never GR's opposite sign. The low-frequency N-mode obeys ω² = [Π(k) − Π(0)]/κ_t(k). Its long-wave speed is c_N = lim_{k→0} √([Π(k) − Π(0)]/κ_t(k))/k.

**Expected size (reasoned, scored below).** A uniform N(t) changes the sea's Hamiltonian as 2H − M, where M is the mass term. H is conserved, so only M creates pairs: κ_t(0) ∝ m² (up to logarithms) and vanishes as m → 0. The spatial stiffness is set by the lattice scale and stays finite. So c_N should exceed 1 and grow as m falls. For physical scales far below the cutoff, the N-mode responds almost instantaneously, which is how GR's constrained scalar sector behaves, reached here by a different route.

## Stage A — paper and sympy

- EH expansion on the counted family (above): coefficients −6 and −2. Scored as a derivation check.
- The positivity of κ_t from the spectral sum: a short derivation, recorded in the note.

## Stage B — numerics (reusing GC90's block route, rule G)

- Counted Dirac–Kähler sea, geometric cell rates, as GC90's primary rule.
- Masses m = 0.1, 0.2, 0.5; boxes L = 24 and 32.
- Axial N modes j = 0 (uniform), 1, 2, 4, 8, with all transverse momenta, as GC90.
- For each (m, L, j): the static Π(k) (GC90's `Pi_pert`) and κ_t(k) from the same eigen decompositions.
- Derived: ω_N²(k) = [Π(k) − Π(0)]/κ_t(k), the speed c_N from j = 1 and 2 (k² extrapolation), and the pair threshold 2m for comparison.
- **Separate path:** the full dynamic E₂(ω, k) at three small ω (0.01, 0.02, 0.04 × 2m), with κ_t from a fit in ω², against the analytic sum.

**Scored predictions:**

| | Prediction | Role |
|---|---|---|
| S1 | EH expansion on the counted family gives −6 ḟ² − 2(∇f)² (sympy) | GR comparison |
| S2 | the static spatial stiffness from this code reproduces GC90's K_DK (4.859 at m = 0.2, 4.851 at m = 0.5, L = 32) within 1e-3 relative | same machinery |
| S3 | κ_t(k) > 0 for every (m, L, j); the dynamic-fit κ_t agrees with the analytic sum within 1e-4 relative | positivity: the counted vacuum gives N normal inertia, unlike GR's opposite sign |
| S4 | κ_t(0) falls steeply with m: κ_t(0; m = 0.1)/κ_t(0; m = 0.5) < 0.2 (pure m² gives 0.04; logarithms may raise it) | only the mass term lets a uniform N(t) create pairs |
| S5 | c_N(m = 0.2) > 1, and c_N(m = 0.1) > c_N(m = 0.2) > c_N(m = 0.5), at L = 32, with the L = 24 → 32 change below 2% | long-wave N changes spread faster than light, and more so for lighter matter |

## Frozen interpretation

- **S1–S5 pass.** The counted vacuum makes N a field with normal inertia (not GR's opposite-sign mode), and its long-wave changes spread faster than light, growing without bound as the matter mass falls below the cutoff. In the physical limit, N then behaves like GR's constrained scalar sector, adjusting almost instantly to its sources, but it does so as a very stiff field rather than as a constraint. Open questions for the next step:
  - whether such a field radiates (monopole scalar radiation from sources whose q changes), to compare with binary-pulsar limits;
  - whether superluminal N signals can carry information: they would if ω_N(k) stays below the pair threshold at the k where c_N > 1.
- **S3 fails** (some κ_t < 0). The positivity argument is wrong for this lattice Hamiltonian; recheck before reading anything.
- **S5 fails with c_N ≈ 1** (within 5% at all m). N-waves travel at light speed and GC37C's assumption is derived. N is then a propagating scalar, like Nordström gravity, and scalar radiation must be confronted with observations.
- **S5 fails with c_N < 1.** N-changes lag light. Gravity's scalar sector would be slower than light, which needs explaining.
- **S2 fails.** The machinery disagrees with GC90; fix before reading.

## Budget

- Stage A: seconds.
- Stage B: 3 m × 2 L × 5 j, one 8L × 8L eigen decomposition per transverse momentum (L² of them), plus the ω-fit path. GC90's comparable scan was 0.10 core-h. Estimated ≤ 0.2 core-h.
- **Cap 0.5 core-h.**

## Limits

- One vacuum (the counted DK sea, rule G); the scalar fields of GC90's mixture are left out, since GC99 excludes second-order scalars.
- Linear response, low frequency; the N-mode above the pair threshold is not followed.
- Only the N (lapse) sector. Shift and tensor modes, which carry GR's waves, are not part of this model.
- κ_t comes from the sea alone. Matter's own N-dependence in time and any LNO subtleties at finite frequency are assumed absent (no Ṅ terms in count variables).

## Implementation notes (before production, 2026-12-04)

- Code: `src/exgc102_stageA.py` (sympy) and `src/exgc102.py` (imports GC90's `incidence_block`, `block_parts`, `block_derivs`, `assemble`, `eps2` and GC87's `transverse`; one eigen decomposition per transverse momentum gives Π, κ_t and the dynamic E''(ω) together). Axial modes j = 0, 1, 2, 3, 4, 8 (j = 3 added so the static stiffness can be fitted exactly as GC90's `ests` did: quadratic in k̂² = 4 sin²(πj/L) over j = 1–3, coefficient of k̂²). Workers: 2.
- **Stage A ran before this note** (seconds): −6 ḟ² − 2(∇f)² after integrating 24 f f̈ by parts; S1 holds.
- **Speed definition:** c_N² = K/κ_t(0) with K the fitted static stiffness (per k̂²); also the per-mode ω_N²(k) = Π_ren(k)/κ_t(k).
- **Separate path:** κ_t from a quadratic fit of E''(ω)/sd in ω² at ω = (0.01, 0.02, 0.04) × 2m.
- **Development run (L = 16, m = 0.2; discarded):** Π_ren(j = 0) = 0 (LNO); Π_ren/k̂² at j = 1 is 4.87 (GC90's K ≈ 4.86); κ_t = 0.0058 (j = 0), 0.0121 (j = 1), 0.0223 (j = 2); the fit path agrees to all printed digits. ω_N² = 61 at j = 1, so ω_N ≈ 7.8, against a smallest pair gap of 0.40.
- **Disclosed before production: the low-frequency expansion is outside its range.** The formal N-mode frequency is about 20 times the pair threshold, so the ω² expansion that defines c_N does not describe a real wave. The scored S5 compares the formal c_N as frozen. The reading will be that N has no propagating mode below the pair threshold: on matter's time scales it responds adiabatically, that is, effectively instantaneously. What happens above the threshold, where pairs are created and the response is absorptive, is outside this plan.

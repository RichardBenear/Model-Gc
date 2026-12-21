# EX-GC160 plan: axial torsion stiffness across momentum (and Euclidean frequency) in the counted vacuum

2026-12-21 · EXPLORATORY · Claude (design, implementation, runs, analysis); Codex suggested as reviewer and recomputer.
PI go-ahead 2026-12-21 15:52 UTC ("Make it EX-GC160. Go ahead."), cap **1 core-hour, cloud**, in-run stop 0.9.
Forecasts below are frozen with this commit, before any production record. CVM, our construction.

## Question

[EX-GC159-P26](../results/EX-GC159/P26/README.md) showed that axial-torsion exchange gives only 2/ν of the strength
needed for a mass gap **if the torsion stiffness K is constant** (the value at zero momentum). Its §D adds a necessary
condition: a continuous onset needs K to fall somewhere to at most 1/8 of its zero-momentum value. GC130 measured K only
at q = 0 and q = 2π/64. This study measures the whole curve on the same lattice and asks two questions:

1. **Does K dip to 1/8 of K(0) anywhere** on the Brillouin zone (real Euclidean momentum, which by the lattice's
   hypercubic symmetry also covers Euclidean frequency along the time axis)?
2. **Is there a light, propagating torsion mode below the pair threshold?** That would be a zero of the transverse K at
   negative q² = −κ² with κ below 2 × (lightest mass) = 0.2 (real frequency, zero spatial momentum).

## Construction (unchanged from GC130 Part B)

Construction A at GC130's settings: flat metric, the GC129 operator (Whitney Hodge, S = M^½, cell-centre placement P_c),
design A at s = 1 (masses 0.1–0.6, PV weights from `exgc129.FL`), axial torsion vertex T = Σ b_d L^d L^5 placed with
P_c. No subtraction for torsion (as GC130).

**Observable.** For a real plane-wave b(c) = B cos(q·c) with polarisation e (b = B e cos), the vacuum cost per site to
second order is K(q) B²/4, so that K(0) is GC130's K_T. In momentum space, with H(k) = F_k G(k) F_k^†,
G = (A(k) + m)^{-1}, F_k = diag(f(k)) the placement factors of `exgc130.W_uniform_b`, and T_e = Σ e_d L^d L^5,

  K_e(q) = Σ_flavours w · Re ⟨ tr[ H(k) T_e H(k+q) T_e ] ⟩_k .

This is the exact second derivative of GC130's cost; gates G1–G3 check it against GC130's own engines and records.
For q along an axis (z) the k_z sum is a uniform grid of Lz points (so k + q stays on the grid) and the three other
directions use GC130's mapped grid (Lt, a = 0.9). All q = 2πn/Lz are obtained at once by a circular correlation in k_z.

**Channels.** Transverse (q along z, b along x; x, y and t are equivalent) and longitudinal (b along z).

## Desk results already in hand (committed with this plan, not scored)

- Continuum, design A ([`src/exgc160_cont.py`](../src/exgc160_cont.py)): K_T(q) = (4/2π²) Σ c ∫₀¹dx [m² + q² x(1−x)]
  ln(m² + x(1−x)q²), K_L(q) = the m² part only. K(0) = 0.02872 (GC130's forecast).
  - K_T/K(0): 0.973 (q = 0.098), 0.900 (0.2), 0.703 (0.4), 0.378 (0.8), 0.278 (1.0), 0.142 (1.5), 0.082 (2), 0.033 (π).
    It reaches 1/8 at q ≈ 1.61. K_L reaches 1/8 at q ≈ 2.30.
  - At negative q² (real frequency) K_T rises: 1.030 at κ = 0.1, 1.128 at κ = 0.19. No zero below threshold.
  - **Correction to GC130's Stage 0:** that forecast gave K_T(q)/K(0) − 1 = +0.028 at q = 2π/64. The q² term actually
    has the opposite sign (−0.027 here), which matches GC130's measured −0.030. GC130's B3 bound was on the magnitude
    only, so its verdict is unchanged. Torsion stiffness falls with momentum; the torsion field has a finite range.
- **Consequence for P26 (continuum, P25/P26 family, [`src/exgc160_feedback_desk.py`](../src/exgc160_feedback_desk.py)).**
  Since K(q) → 0 at large q, P26's bound 4⟨R⟩/K_min is not informative. Computing the leading scalar-exchange feedback
  with the momentum-dependent K of the same family instead gives **0.258** at zero trial mass (0.251 at y = 0.01,
  0.243 at y = 0.09), about twice P26's constant-K value 0.125 and still about 4× below the onset value 1. This uses
  zero external momentum and the scalar projection, as P26.

## Gates (development, before production)

| | Pass if |
|---|---|
| G1 | K_e(q) from the momentum formula equals the symmetric second difference of GC130's planar engine `W_planar` (Lz 16, Lt 4, B = 1e-3, n = 1 and 3, both polarisations) to ≤ 1e-3 relative |
| G2 | K_e(0) equals the symmetric second difference of `W_uniform_b` (Lz 16, Lt 4, B = 1e-3) to ≤ 1e-3 relative |
| G3 | at GC130's production grid (Lz 64, Lt 12): K_e(0) within 2% of GC130's 0.02476 (z) / 0.02467 (x) (GC130 used finite B = 0.01), and K_e(2π/64)/K_e(0) − 1 within 0.003 of GC130's −0.0011 (L) / −0.0301 (T) |
| G4 | the small-q extrapolation procedure used for F3 (even polynomial fit in q² on q ≤ 0.4, then evaluated at q² = −κ²), applied to the exact continuum curve, reproduces the exact continuum values at κ = 0.1, 0.15, 0.19 to ≤ 0.02 |

## Production

Axis direction, Lz = 128 (q step 0.049, n = 0…64 up to q = π) at Lt = 12; checks Lz = 64 (Lt 12) and Lz = 128 at
Lt = 14. Reported (not scored): the body diagonal [1111], full uniform antiperiodic grid L = 16 and 24.

## Forecasts (frozen)

| | Pass if | Confidence |
|---|---|---|
| F1 positivity | K_T(q) > 0 and K_L(q) > 0 at every sampled axis q in (0, π] | moderate (continuum positive; lattice edge unknown) |
| F2 continuum shape | \|K_T(q)/K_T(0) − continuum\| ≤ 0.05 at q = 0.2 and 0.4 (continuum 0.900, 0.703); same for K_L (0.987, 0.904) | moderate |
| F3 no light mode | the extrapolated K_T(−κ²)/K_T(0) stays ≥ 0.5 for all κ ≤ 0.19 | moderate–high |
| F4 dip | min over the axis of K_T(q)/K_T(0) ≤ 1/8 | low–moderate (continuum reaches it at q ≈ 1.6; the lattice BZ ends at π) |

## Reading the outcomes

- **F3 passes:** no light propagating torsion mode; torsion stays a short-range (contact-like) field and cannot form
  long-lived coherent states at low energy in this vacuum. Richard's micro-geon spin idea would then need a different
  carrier (for example topology, as in GC08/GC12).
- **F3 fails:** a light axial mode exists; that would be a new prediction and the main result.
- **F4 passes:** P26's constant-K argument is not sufficient by itself, and the momentum-weighted feedback (desk value
  0.26 in the continuum) is the relevant number. The mass route through torsion would still fall short unless the
  lattice curve differs strongly from the continuum.
- **F4 fails:** P26's necessary condition is not met on this lattice, so torsion exchange is excluded as a continuous
  onset mechanism here.
- **F1 fails:** a negative stiffness at some momentum means the torsion-free vacuum is unstable there (condensation at
  finite wavelength). That would overturn GC130's "pinned" reading at that scale.

## Separate recompute (written before production)

A direct loop over k for selected q (no FFT correlation, explicit 16 × 16 matrices, independent placement code), and an
independent re-evaluation of the continuum numbers. Shared dependencies: the operator builders `exgc104.dmat`,
`exgc127s2c.Y.Bgen` and the flavour list.

## Cost

Development timing: the full axis sweep needs one pass over Lz × Lt³ momenta (Lz 128, Lt 12: about 2.2e5 points, six
flavours). Expected well under 0.2 core-h in total. Stop at 0.9 core-h by ledger.

# EX-GC105 plan — where does the shear instability come from? (frozen versus Galerkin Hodge, small-q limit)

2026-12-04 | EXPLORATORY | Claude | Planned at the PI's request ("go ahead", 16:43 UTC, on the Codex-ordered follow-up to GC104, `review/EX-GC104_codex_review.md`). **PI go-ahead 2026-12-04 16:45 UTC ("go ahead and run it"), cap 1 core-h.** Our construction; not LaViolette's Model G and not Chain Theory.

## Why

GC104 found that its frozen Hodge rule makes the × shear unstable along the lattice axes. The rule lumps same-orientation cells and averages cross-orientation pairs within each cube. Along the axes the × shear has negative stiffness, and the full response has growing roots γ ≈ 0.37–0.39. Codex's review raised two open questions:
1. Is the sign a property of the small-q limit, or of the box fits?
2. Which part of the response drives it, and does a consistent finite-element Hodge rule remove it?

This study answers both cheaply, along [100] and [111], before any new direction scan.

## Two Hodge rules

- **F (frozen, GC104).** Metric constant in each cube. Same-orientation cells lumped, G^aa/2^(D−k) per cell per cube. Cross-orientation pairs get G^ab/4^(D−k). Flat M = 1.
- **W (Whitney / Galerkin, new).** The cubical Whitney k-form of a cell is Π_{i∉I} φ_{s_i}(x_i) dx^I, with φ₀ = 1 − x and φ₁ = x on the unit cube. Its mass matrix per cube is exact for a cube-constant metric:

  M^W_IJ(C) = G^{ab}(g_C) × Π_i w_i, where w_i = 1/3 (i in neither orientation, same offset), 1/6 (neither, different offset), 1/2 (exactly one), 1 (both).

  W is symmetric positive definite for any positive metric. At flat metric it couples parallel cells: diagonal (2/3)^(D−k), and M(p = 0) = 1, so the long-wave normalisation equals F's. The flat matter operator S = M^{1/2} d M^{−1/2} then differs from GC90's at O(p²).

Both rules use the counted operator H = S + S† + mΓ with S = M_{k+1}^{1/2} d M_k^{−1/2}, the same metric family g = exp(ε c e), and lapse 1. Space-only sea, continuous time (GC104 Part A).

## Stage 1 — rule F, small-q limit by Bloch sums (no box fits)

- GC104's Bloch engine at **off-grid** momenta q = q n̂ with q ∈ {0.02, 0.04, 0.08}. The p-sum runs over a dense grid that approximates the Brillouin-zone integral, L_p = 64 and 96.
- K_AB = lim Π_ren,AB(q)/q², from a fit Π_ren = Kq² + Qq⁴ over the three q values. κ_AB(0) comes from the uniform mode.
- **Decomposition.** Π_ren is split into its contact part (the second metric variation, Σ_occ⟨A₂⟩) and its pair part (first-variation vertices, 2Σ|A₁|²/Δ), each subtracted at q = 0.
- Directions [100] and [111]; tensors e₊ and e×; m = 0.2 and 0.5.

## Stage 2 — F versus W, axial shear, block route with exact square roots

- Real space along x (L = 16) and Bloch momenta in y and z. M(ε) is built exactly for each rule. The square roots are taken exactly (eigen decomposition of M).
- A₁ and A₂ come from ±h differences of H(ε), with h = 1e-4 and a 5-point check. They are projected on the flat eigenbasis. Results:
  - Π(j) = contact + pair, for j = 0–3;
  - κ = Σ 2|A₁|²/Δ³;
  - K from the GC104 estimator (fit over j = 1–3);
  - the full response D_R(ω) on the real and imaginary axes (growing roots).
- Tensors e₊ and e× along [100]; m = 0.2 and 0.5.
- **Flat dispersion.** Lowest positive band of each rule along [100] and [111] at m = 0 (the massless DK p-form sector, which also stands for the photon on this discretisation), compared with p̂ and |p|.

## Scored predictions

| | Prediction | Role |
|---|---|---|
| S1 | **Sound.** (a) Stage 2 rule F reproduces GC104's Bloch Π at L = 16 for j = 0–3, both tensors, ≤ 1e-7 relative. (b) contact + pair equals a 5-point difference of the total energy, ≤ 1e-6. (c) The W mass matrix is positive definite and M^W(p = 0) = 1, to 1e-12. (d) Stage 1's L_p = 64 → 96 change in K is ≤ 1e-3 relative. | the machinery |
| S2 | **Rule F, small-q limit:** K×× < 0 along [100] at both masses, with \|K_direct/K_GC104 − 1\| ≤ 5% (GC104's L = 32 fit) | GC104's sign is a property of the limit, not the box fit |
| S3 | **Rule W (main test):** K×× > 0, K₊₊ > 0, κ×× > 0 and κ₊₊ > 0 along [100] at both masses, with no growing (imaginary-axis) root at j = 1 | a consistent Hodge rule removes the shear instability |
| S4 | **Rule W flat dispersion:** massless long-wave speed 1.00 ± 0.01 along [100] and [111] (from the lowest band at \|p\| ≤ 0.2) | W keeps matter and light on the light cone at O(p²) |

We hold no prior on S3. A positive inner product on the matter cochains does not by itself fix the sign of the induced tensor Hessian (Codex). The decomposition is reported whatever happens.

**Reported, not scored:** the contact/pair decomposition for both rules, both tensors and both directions (Stage 1 for F, Stage 2 for F and W at [100]); the + speeds under W; and the [111] stiffnesses under F in the small-q limit, compared with GC104.

## Frozen interpretation

- **S3 passes.** The instability came from GC104's inconsistent quadrature. Next: rerun GC104's direction scan and the Euclidean sea with W, and then the gauge identity with lapse and shift.
- **S3 fails.** Both local Hodge rules give an unstable shear in the counted DK vacuum. The decomposition shows which term drives it. Next: the gauge identity with lapse and shift, since the unstable mode may be a constraint or gauge direction rather than a physical tensor, with Y1 as the positive control.
- **S2 fails** (K×× ≥ 0 in the limit, or off by > 5%). GC104's negative stiffness was a finite-q or fit artefact; reread GC104 before Stage 2.
- **S4 fails.** W changes the flat light cone; report it before reading S3 physically.
- **S1 fails.** Fix before reading.

## Budget

- Stage 1: about 2 directions × 2 tensors × 2 masses × 4 q × 2 grids on up to 96³ momenta. Estimated ≤ 0.2 core-h.
- Stage 2: block route at L = 16 (128-dimensional matrices, 256 transverse momenta), 2 rules × 2 masses × 2 tensors × 4 j × 3–5 ε values. Estimated ≤ 0.2 core-h, plus 0.1 for checks.
- **Cap 1 core-h**, with an in-run stop at 0.9.

## Limits

- Space-only sea (continuous time); the Euclidean sea is not repeated here.
- Stage 2 is axial only ([100]); off-axis W needs a Bloch perturbation with a non-identity M₀ and is left for a follow-up if S3 passes.
- Lapse and shift are not included; the gauge identity is not tested.
- W is the lowest-order cubical Whitney family; other consistent choices exist.

## Implementation notes (before production, 2026-12-04)

- **Code:** `src/exgc105.py`.
  - Stage 1 reuses GC104's Bloch pieces (`first`, `second`, `gf`). It sums the contact part Σ_occ⟨A₂⟩ and the pair part −2Σg/Δ separately, at off-grid q along the unit direction.
  - Stage 2 is a new block route: real space along x, Bloch momenta in y and z, the exact M(ε) per rule from a per-cube entry table, and exact square roots by eigen decomposition.
  - The W entry weights are the plan's 1/3, 1/6, 1/2, 1 products times G^ab.
- **Instrument choices (development, before production):**
  - **Stage 2 step:** A₁ and A₂ use 5-point differences at h = 1e-3, not ±1e-4. With ±1e-4 the round-off in A₂ made contact + pair differ from the 5-point total-energy difference by 3e-6 relative, above S1(b)'s 1e-6. With h = 1e-3 the difference is ≤ 8e-7.
  - **Stage 1 grids:** L_p = 48 and 64 rather than 64 and 96, so the cost fits the 1 core-h cap (about 20 s and 47 s per q). The summand is smooth and periodic, and the sea is gapped (m ≥ 0.2), so the p-sum converges exponentially. S1(d) is read as the L_p = 48 → 64 change. Bounds are unchanged.
- **Development (discarded):**
  - **S1(c):** W is positive definite. Its flat minimum eigenvalue is 1/27 at p = (π, π, π), M_W(0) = 1 to 2e-16, and a curved W block has minimum eigenvalue 0.24.
  - **Flat massless band / |p|** at |p| = 0.05, 0.1, 0.2:
    - F: 0.9999, 0.9996, 0.9983 along [100], and 0.99997–0.9994 along [111];
    - W: 1.0001, 1.0004, 1.0017 and 1.00003–1.0006.
  - **S1(a):** the Stage 2 F block route gives Π(j = 1, ×, m = 0.5) = −0.0764566, against GC104's Bloch value −0.0764567.
  - **Stage 2 at m = 0.5** (K from the GC104 fit, split into contact + pair; κ(0)):

    | rule, tensor | K | contact | pair | κ(0) |
    |---|---|---|---|---|
    | F, + | 0.2028 | 0.1456 | 0.0572 | 0.0255 |
    | F, × | −0.0163 | −0.0108 | −0.0055 | 0.0042 |
    | W, + | 0.3932 | 0.3091 | 0.0841 | 0.0167 |
    | W, × | **+0.1152** | 0.1140 | 0.0012 | 0.0058 |

  - **Disclosed before production: S3 is likely to pass at m = 0.5.** The growing-root check and m = 0.2 are still to run. Under W, the speeds would be about 4.9 (+) and 4.4 (×), even more superluminal than F's.
  - **Stage 1 at q = 0.04 along [100], × at m = 0.5:** Π_ren ≈ −2.7e-5, consistent with K ≈ −0.017.
- **Cost:** Stage 2 about 8 cpu-s per job (32 jobs); Stage 1 about 0.6 core-h. In-run stop at 0.9 core-h.

# EX-GC67 — λ* = 4.26 holds out of sample in depth and survives a finer lattice, but its boost dependence is not that of a pure λ error

2026-11-28 | EXPLORATORY | Claude | PI CLOSED 2026-11-29 | [Plan](../../spec/EX-GC67_plan.md) (pushed before any run; PI go-ahead 21:11 UTC) | 1.87 core-h on the cloud container (Linux, Python 3.13.18, numpy 2.5.3; 4 processes), under the 2 core-h cap. Scoring: `src/exgc67_summary.py` → `summary.json`; recomputation: `src/exgc67_recompute.py` → `recompute.json`. This is our construction, not LaViolette's Model G and not Chain Theory.

## Conclusion

**1. At a new depth (κ₀/3), the frozen λ* = 4.26 predicts all three pairs.** Nothing was refitted.
- With the coincidence-rate source (PN2) at λ = 4.26, R = 1.0004 (predicted 1.000 ± 0.002).
- The plain momentum rule P gives 1.00466 at λ = 4 (predicted 1.0046 ± 0.001) and 0.99715 at λ = 4.26 (predicted 0.9970 ± 0.0015).

**2. On a lattice 2/3 as fine, with the physical setup fixed, the offset does not shrink.**
- R changes by about +0.001 at both λ = 4 and the scalar-only λ = 0. The two changes agree to 0.00017, so the resolution change lives in the scalar/matter sector, not the shift.
- The λ = 4 offset (R − 1 minus the depth part) is 0.00762 on the base lattice and 0.00868 on the fine one, a ratio of 1.14. A leading O(a²) lattice effect would give about 0.44. Removing the scalar-sector change leaves a ratio of about 1.02.

So 4.26 is not a lattice-spacing artefact of the shift coupling at this resolution. It is a property of this setup (rules, packet size, separation, box and fit window, all fixed in physical units here), or of the coupling itself. This study cannot tell those apart.

**3. At V = 0.3 the offset does not scale as V².**
- P at λ = 4 gave R = 1.0027 against the predicted 1.0070 ± 0.003: FAIL. A pure λ error, which scales as V², would give 2.25 × the V = 0.2 offset.
- PN2 at λ = 4.26 gave 0.9969 (predicted 1.000 ± 0.004): PASS, but low by about the same amount as P.
- Both rules therefore carry an extra term of about −0.003 to −0.004 at V = 0.3 that a λ error does not produce. Candidates are the lattice matter dispersion at higher packet momentum and the nominal-V normalisation. No scalar-only control was run at V = 0.3, so it is not attributed.
- With a t ≥ 2 fit, P at V = 0.3 is 1.0048 (it would pass), so this row is also window-sensitive.

| | What was scored | Result | Verdict |
|---|---|---|---|
| P1 | PN2, λ = 4.26, κ₀/3, V = 0.2: R = 1.000 ± 0.002 | 1.00044 | PASS |
| P2 | P, λ = 4, κ₀/3: R = 1.0046 ± 0.001 | 1.00466 | PASS |
| P3 | P, λ = 4.26, κ₀/3: R = 0.9970 ± 0.0015 | 0.99715 | PASS |
| P4 | V = 0.3, κ₀/2: P (λ = 4) 1.0070 ± 0.003; PN2 (λ = 4.26) 1.000 ± 0.004 | P 1.00271; PN2 0.99691 | FAIL (P row) |
| reading | Δ(λ = 0) ≈ Δ(λ = 4) within 0.001 → scalar/matter sector | +0.00090 vs +0.00107 | scalar/matter sector |
| reading | λ = 4 offset shrinks by about 0.44 → O(a²) | ratio 1.14 | does not shrink |

## Checks

- **C1.** At V = 0, PN2 (λ = 4.26) and P (λ = 4.26) rest forces equal P (λ = 4) to 2.4e-5, 2.8e-5 and 2.2e-5 (κ₀/2): PASS (gate 1e-3).
- **C2.** The refined setup's potential at the separation equals the base one's to 8e-5: PASS (gate 1%).
- **C3.** The base-lattice P at κ₀/2, V = 0.2, λ = 4 reproduces 64's F₁ exactly (difference 0.0): PASS.

## Recompute

F₁ was refitted by an explicit [1, t, t²] least-squares design matrix on the saved pair-minus-single histories. The full window reproduces every R to 1e-15. With t ≥ 2 (t ≥ 3 on the fine lattice, the same physical time):
- P1, P2, P3: 1.0010, 1.0052, 0.9977. All shift up by about 0.0005 together, and the differences between them are unchanged.
- P4: P 1.0048, PN2 0.9991.
- Resolution: Δ(λ = 4) = +0.00112, Δ(λ = 0) = +0.00097, offset ratio 1.13.

Shared with the scoring path: records, builders, evolve.

## What this means

- **4.26 transfers.** As a calibration of this pair experiment, it predicts held-out depths to within a few 10⁻⁴ (66's PN2 depth-flatness plus 67's P1–P3).
- **It is not shift-sector lattice spacing.** A 2/3 refinement moves the scalar sector and leaves the shift-sector offset essentially fixed.
- **But it is not a clean "λ is 6% weak" either.** The V = 0.3 rows show a second, boost-dependent piece of similar size, and it is not V².

Before 4.26 can be read as the coupling, the boost dependence needs its own control: the scalar-only rule at V = 0.1, 0.2 and 0.3, and the free single packet's measured velocity and γ in place of the nominal V. That separates matter dispersion from the shift. Codex 66's priority 2 (reciprocity and energy accounting in an evolving well) is otherwise next.

## Deviations

- None in procedure. P4's P row failed as registered.
- The fine-lattice t ≥ 2 recompute uses t ≥ 3, the same physical time. The plan said only "t ≥ 2".

## Review correction (2026-11-28, after `review/EX-GC67_codex_review.md`)

Two statements above go further than the data. The record above is kept as written.
- "4.26 is not a lattice-spacing artefact of the shift coupling" is withdrawn. The grid comparison shows that the *change between the two grids* is common to λ = 4 and λ = 0. It does not locate the offset common to both grids. The 1.14 ratio uses the coarse grid's depth correction on both grids. PN2 at 4.26 was not run on the fine grid, so the weighted rule's fine-grid calibration is unmeasured.
- The V² departure is better stated with the same fit window at both speeds: R(0.3) − [1 + 2.25 (R(0.2) − 1)] = −0.00437 (full window) and −0.00407 (t ≥ 2). Two speeds do not identify its origin. The arms also change both rule and multiplier.
- The two plain-P runs at κ₀/3 interpolate to unity at λ ≈ 4.16 at that finite depth. That is a diagnostic, not the κ → 0 value.

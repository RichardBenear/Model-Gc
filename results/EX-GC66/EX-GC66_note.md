# EX-GC66 — counting the momentum source at the two-site coincidence rate removes the depth drift; λ at linear order is about 4.26 here, not 4

2026-11-28 | EXPLORATORY | Claude | PI CLOSED 2026-11-29 | [Plan](../../spec/EX-GC66_plan.md) (pushed before any run; PI go-ahead 20:39 UTC) | 0.74 core-h on the cloud container (Linux, Python 3.13.18, numpy 2.5.3; 4 processes). Scoring: `src/exgc66_summary.py` → `summary.json`; recomputation: `src/exgc66_recompute.py` → `recompute.json`. This is our construction, not LaViolette's Model G and not Chain Theory.

## Conclusion

**1. Weighting the momentum source by 37B's two-site coincidence rate, W = N_x N_{x+a}, with nothing tuned, makes the co-moving pair's R depth-independent.**
- PN2 gives R = 1.00778, 1.00787 and 1.00814 at κ₀/2, κ₀ and 2κ₀: flat to ±0.0002.
- The momentum rule P runs from 1.0031 to 0.9897 over the same depths.
- The exponent at which the depth slope vanishes, interpolated from per-local-tick (k = −2), plain (0) and coincidence-rate (2) weights, is k* = 1.89. It is 1.61 with a t ≥ 2 fit, where PN2's spread is 0.0025 against P's 0.0130.

So the counting rule that gives light bending its factor 2 (a two-site coincidence fires at coordinate rate N_x N_y) also removes the shift's nonlinear, boost-breaking error. This is the first time one counting rule has fixed both sectors.

**2. At linear order λ = 4 is not exact in this lattice.**
- R(P) is linear in κ down to κ₀/4: 1.00543, against the predicted 1.0054.
- The λ-slope measured here is −0.0292 (κ₀/2) and −0.0312 (2κ₀).
- The κ → 0 intercept 1.0076 then gives λ*(κ → 0) = 4.26 (4.26 with t ≥ 2 as well).
- PN2, flat at 1.0079, says the same at every depth.
- 52/53's λ* = 3.91 was the value at κ₀, where the nonlinear error happened to offset most of the linear one (at κ₀: 3.95 here).

| | What was scored | Result | Verdict |
|---|---|---|---|
| P1 | R(P, κ₀/4) = 1.0054 ± 0.001 | 1.00543 | PASS |
| P2 | dR/dλ = −0.0294 ± 0.003, equal at κ₀/2 and 2κ₀ to 0.002 | −0.0292, −0.0312 (difference 0.00198) | PASS (at the edge) |
| P3 | ΔR = −0.02943 (λ_eff − 4) ± 0.0015 for PN2, PNm2, RPN2 | shallow PN2 and PNm2 pass; deeper and RPN2 rows exceed the formula by 20–60% | FAIL |
| P4 | \|PN2 depth slope\| < P's 0.0089 per κ₀ | 0.0002 | PASS |
| reading | PN2 flat within ±0.002 | ±0.0002 (t ≥ 2: spread 0.0025) | flat |
| reading | λ*(κ → 0) within 4.00 ± 0.05 | 4.26 | not 4 |

## Checks

| | | | |
|---|---|---|---|
| C1 | PN2 rest force = P's at κ₀ | 2.5 × 10⁻⁵ | PASS |
| C2 | at N ≡ 1 all weighted rules = P | 0 | PASS |
| C3 | RPN2 Hermitian; ⟨H_β⟩ = −Σ βWP | 1.6e-15, 1.2e-15 | PASS |

**Recompute.**
- An explicit design matrix reproduces every number.
- The t ≥ 2 variants are in `recompute.json`: λ* = 4.26 and k* = 1.61.
- Shared dependencies: records, builders, evolve.

## Caveats and deviations

1. **P3 failed.** The t = 0 strength formula, which held for flat-weighted sources in 64/65, underpredicts the effect of N-weighted sources in deeper wells by 20–60%. The weight is evaluated in the evolving N, and a weight that reads N responds to the well's own dynamics, not just its initial depth. So for these rules the linear-strength shortcut is not reliable. The flatness result does not use it: it is read directly from R.
2. **RPN2 (reciprocal) overshoots.** Its slope is +0.012 per κ₀, the opposite sign to P's. With the weight at both ends the source is effectively N⁴-weighted. So PN2's flatness belongs to a source-only weight with the coupling left canonical, which is not one interaction. A reciprocal form that is also flat would need the weight split, e.g. N_xN_y at the source and none at the coupling. Whether that conserves energy in a real well was not measured.
3. **λ*(κ → 0) = 4.26 may not be a shift property.** The pair ratio at κ → 0 could carry a lattice offset from the scalar sector (the packet's lattice dispersion at V = 0.2) that any λ then compensates. This study cannot separate the two. A V-scan at κ → 0 (offset ∝ V² for both, but with different V⁴ terms) or a finer lattice would.
4. **The λ-slope differs by 0.002 between depths**, right at P2's edge. So λ* depends slightly on which slope is used: 4.24–4.26.

## What it means

- **Mechanism.** The two-site coincidence rate is now doing two jobs with nothing tuned. It gives light its factor 2 (37B), and it makes the shift's source read the well correctly, so the boost survives at every depth. That is evidence that the coincidence count is a real ingredient of the mechanism, not a fitting device.
- **The 4.** It is not yet explained, and the linear-order number in this lattice is 4.26, not 4. Before asking a count to produce "4", the lattice offset (caveat 3) has to be removed. If it is a scalar-sector artefact, the true linear λ may still be 4. If not, the lattice shift coupling is about 6% weak.
- **Suggested next (not approved):**
  1. A V-scan at κ₀/4 with P and PN2, or a finer lattice, to split caveat 3.
  2. A reciprocal form of the coincidence-rate rule, with energy exchange measured in a real well.
  3. The token-level tally that produces W·P from discrete events.

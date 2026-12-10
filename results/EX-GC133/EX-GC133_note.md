# EX-GC133 Stage A: relabelling cost on labelled vs random substrates (1+1D) — EXPLORATORY

Status: run 2026-12-09 (cloud, 0.135 core-h of the 0.5 cap), **PI CLOSED 2026-12-10 13:59 UTC** (Richard: "close 129 and 133"); registered verdicts unchanged. Plan `spec/EX-GC133_plan.md` (forecasts
frozen in 4bd01a3; driver, scorer, recompute and gates committed before production in b55947f). CVM, our construction.
Claude did the design, code, run and analysis.

## Conclusion
A pure relabelling (moving the points around while keeping the geometry the same) costs the counted vacuum nothing
on a random Poisson substrate built intrinsically, and costs a lot on a labelled one. In numbers, per strain²:
- regular grid with fixed connectivity (R): 0.28 to 0.62, i.e. the relabelling acts like a physical strain;
- Poisson points with frozen coordinate connectivity (P-fix): about 0.48, also a real cost;
- Poisson points, Delaunay in the metric, exact distances (P-exact): zero to round-off (≤ 1e-12) once the flat
  reference triangulation is itself fully Delaunay;
- the same with GC128's midpoint-metric lengths (P-mid): a small residual ≈ −0.09 q², i.e. 0.1–0.6% of R at the
  longest wave (L 32, n 1). It is the length approximation's error and goes away at long wavelength.

So the random substrate removes the "relabelling is physical" problem that GC132 measured as ρ_g on the hypercubic
lattice, provided the substrate is built from the metric itself. Five of six forecasts pass. A3 (P-exact exactly free)
FAILED as scored, because of a reference slip, not physics (below).

## Scores (frozen, central difference at ε = 0.12)
| | forecast | result | score |
|---|---|---|---|
| A1 | K_R ≥ 0.2, all channels (L 32, n 1) | 0.277–0.622 | pass |
| A2 | P-fix mean ≥ 0.2 and ≥ 5σ | 0.474–0.501, ±0.015–0.017 | pass |
| A3 | \|K_P-exact\| ≤ 1e-6, every sample | ≤ 1e-12 at L 16/32; 0.0048 for 2 of 10 samples at L 48 | **FAIL** |
| A4 | P-mid long_x K/q² in [−0.16, −0.04], slope 1.6–2.4 | −0.092, −0.086, −0.080; slope 1.90 | pass |
| A5 | fixed q = 2π/16 within ±40% of mean | −0.0158, −0.0132, −0.0147 | pass |
| A6 | \|K_P-mid\| ≤ 0.05 K_R (L 32, n 1) | ratios 0.0007, 0.0010, −0.0057, −0.0060, −0.0052 | pass |

Gates (before production): G1 0.0, G2 3.6e-15, G3 K_R(0) 0.61751 (target 0.6175 ± 0.5%), all pass. Inverse-map
residual in production ≤ 7.1e-15.

## Why A3 failed (post hoc, `src/exgc133_posthoc.py`, `EX-GC133_posthoc.json`)
The ε = 0 reference used scipy's periodic Delaunay without the flip pass, while every perturbed P-mid/P-exact complex
was flipped to Delaunay. For 6 of 153 records the reference was 1–2 flips short of Delaunay (2 P-exact at L 48, 2 P-fix
at L 48, 2 P-mid at L 32). The P-exact offset is the same in all 52 perturbed values of a record, which marks it as a
reference effect. With flipped references the P-exact maximum is 2.6e-12, P-mid long_x coefficients become −0.102,
−0.088, −0.081, and A5/A6 readings barely move. The registered A3 FAIL stands.

## Recompute (`src/exgc133_recompute.py`, `EX-GC133_recompute.json`)
- Least squares over ε = ±0.06, ±0.12 (ε → 0 curvature) reproduces every pass/fail (scores_match true). The P-mid
  values are noisier this way (four parameters from four points, so it is an exact interpolation): A4 coefficients
  −0.068, −0.139, −0.069, slope 2.01.
- P-exact congruence check (3 samples, L 32, all channels, ε ±0.12): after flips the mapped complex has the same
  triangles as the flipped flat Delaunay of Y, with side lengths equal to 1.4e-14. That is the direct reason W is
  unchanged.
- Disclosure: the recompute's P-exact part was changed after the run. The first version re-embedded each triangle
  and skipped flips; X's coordinate Delaunay is not Delaunay in the mapped geometry, so it gave ΔW ≈ −250 (meaningless).
  Re-embedded local frames also break the flip routine's edge matching, so the check is now combinatorial plus
  side lengths rather than a second W.

## What it means for the programme
- The hypercubic lattice's gauge-identity residual (GC132 ρ_g, shrinking as s^2.1) is a labelled-substrate effect.
  A substrate that is "number = volume" and built intrinsically has none, at every order.
- What remains is the approximation used to give each simplex its geometry: midpoint lengths leave a q² residual
  (here −0.09 q² per strain² in 1+1D), which is a lattice-derivative error, not a preferred-frame one.
- Stage B (4D random spinor substrate, with a 2+1D Hodge step first) is outlined in the plan only and needs its own
  go-ahead.

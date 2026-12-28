# EX-GC227: Stage A stopped at its gates. Neither cell rule gives a usable Dirac–Kähler fermion on the raw 4D random network

2026-12-28 | Claude | EXPLORATORY | Go-ahead: "go ahead" (Richard, 2026-12-28 03:47 UTC, Stage A, cap 2 core-h requested in the plan) | CVM, our construction.

- **Plan:** [spec/EX-GC227_plan.md](../../spec/EX-GC227_plan.md).
- **Code:** `src/exgc227.py` (Stage A engine), `src/exgc227_dev.py` (Stage 0).
- **Records:** `test.json` (G1), `gate.json` (one full network at two amplitudes), `dev.json` (Stage 0).
- **Cost:** about 0.3 core-h of Stage A's 2, cloud, plus about 0.5 for Stage 0.
- **Not scored:** no forecast was frozen and no production network was run.

## Conclusion

1. **The machinery works.**
   - G1: the exact weight formula equals the brute-force Hodge-Laplacian sum to 1e-15.
   - The complex has the torus's Betti numbers (1, 4, 6, 4, 1) and d² = 0.
   - The Whitney stiffness equals the textbook P1 finite-element matrix to 5e-11.
   - The amplitude check holds to 0.3%.
   - On the same network the paired controls reproduce earlier results: the GC203 scalar gives κ = +0.0058 (GC203: +0.0058) and the GC202 Wilson fermion gives −0.021 (GC202: −0.019).
2. **The Whitney rule is unusable on this network.**
   - Its own scalar piece, which is a scalar with the same cells, gives κ = +93 on the gate network. That is 16,000 times the Voronoi scalar on the same network. The whole fermion gives −134.
   - Both numbers are artefacts. The likely cause is slivers: flat 4D Poisson–Delaunay simplices with normal edge lengths but almost no volume. Their finite-element weights reach 46 against a median of 0.42, and they swing wildly when the geometry changes.
   - That slivers are the cause is an inference. The size of the artefact is measured.
3. **The Voronoi rule fails for the opposite reason.**
   - It is well behaved for the scalar, but the higher-form stars use dual Voronoi faces. On 4D Poisson points those span about 10 decades and go to zero at every Delaunay flip (Stage 0).
   - The weight then carries −ln(face size) terms that diverge at flips. Their response to curvature is dominated by near-flip faces.
4. **What this means.** The obstruction is specific to the construction, not a result about fermions or about gravity. The question "does the fermion's repulsion come from the Wilson term?" is still open. Raw Poisson–Delaunay networks lack the shape regularity that differential forms beyond degree 0 need. GC133E's Whitney engine ran on random substrates, but it measured only uniform strain, where slivers enter differently.

## Numbers (gate network, box 4 × 4 × 8 × 4, 504 points, mass 0.6, shear ripple n = 1)

| | κ (positive = attraction) |
|---|---|
| Dirac–Kähler pieces S_0, S_1, S_2, S_3 (Whitney) | −186.2, +19.5, +28.7, +3.7 |
| Dirac–Kähler total (Whitney) | −134.3 |
| scalar, Whitney rule (= −S_0 / 2) | +93.1 |
| scalar, Voronoi rule (GC203 construction) | +0.0058 |
| Wilson fermion r = 1 (GC202 construction) | −0.0207 |

## Options from here (not run)

- **Spinor fermion with a doubler term that obeys the Lichnerowicz identity.** Add r·R/8 to the GC202/206 Wilson term, using the existing engine and cells. This is the plan's Stage C and the physical target, and it is cheap. Caveat: R has to come from the geometry, either the imposed metric or the network's deficit angles. It is the minimal identity-respecting regulator, but it is still a chosen regulator.
- **Voronoi-star Dirac–Kähler with exact intrinsic duals.** A one-to-two network check would show whether the flip singularities spoil the ripple response. They are expected to.
- **A shape-regular substrate** (for example a weighted Delaunay that removes slivers). This changes the CVM substrate itself, so it would be a new study.

# EX-GC227 (EXPLORATORY): one Wilson fermion ATTRACTS once its doubler term obeys the Lichnerowicz identity (Stage C); the Dirac–Kähler route stopped at its gates (Stage A)

Model Gc / CVM work is our own construction. Status: done, closure on merge of PR #266 (PI CLOSED on merge of PR #266, unless the PI says "it's open").

## Stage C result (2026-12-28, 0.39 core-h, frozen row in explore/LOG.md)

**Conclusion.** The GC202 Wilson fermion repels only because its doubler term is the bare spinor Laplacian. Adding the curvature term that the exact identity −D² = ∇*∇ + R/4 requires, (r/8)·a_i·R_i·V_i per point, turns one fermion from weak repulsion into strong attraction on every network. No extra scalars are needed. But the attraction is a regulator-scale (doubler) term: its size depends on the Wilson strength r, so G is still set by the regulator, not predicted.

| shear κ, box 4×4×8×4, m 0.6, mean ± SE | r = 1 (12 networks) | r = 0.5 (8 networks) |
|---|---|---|
| plain Wilson (GC202 repeat) | −0.0196(6) | −0.0137(10) |
| Lichnerowicz shift | +0.1264(10) | +0.0964(11) |
| **corrected fermion** | **+0.1068(11)**, min +0.100 | **+0.0826(16)**, min +0.075 |
| real scalar (GC203 repeat) | +0.00565(12) | +0.00565(17) |
| corrected / scalar | 19.0(5) | 14.7(6) |

Forecasts as frozen: C1 (corrected κ > 0 on every r = 1 network) PASS; C2 (shift in [0.08, 0.18]) PASS; **C3 FAILED**: corrected κ at r = 0.5 is positive, but shift(0.5)/shift(1) = 0.76, outside [0.3, 0.7] (the fermion propagator at each point grows as r falls, so the shift is not linear in r); C4 (direct check to 1e-3) PASS at 8e-6. Extra networks beyond the frozen 12/8 (3 and 1) agree (+0.1075 overall at r = 1).

**Separate path.** On networks 0–1 of each set the full corrected operator was assembled and differentiated directly (dense slogdet); κ agrees with the trace formula to 2e-7. Plain Wilson and scalar reproduce GC202 (−0.0189, −0.0127) and GC203 (+0.0058) on new networks.

**Reading.** In the continuum, one Dirac fermion induces about twice a real scalar's 1/G with the same cutoff. The lattice ratio, 15–19, fits the 15 doublers (each a heavy Sakharov fermion once the identity holds). So the identity-respecting regulator fixes the sign, which is the obstruction the PI asked about, and shows that it was specific to the construction (a regulator missing a curvature term), not fundamental. The size is not fixed: the doublers dominate and scale with r.

**Disclosed choices.** R_i is the scalar curvature of the imposed ripple metric at each point, not the network's own deficit angles. a_i = Σ star·l² / Σ star·l is the local normalisation of the Wilson term (exact for quadratic functions). For a TT ripple R is second order, so the shift is exact at second order; the uniform-squeeze channel has R = 0.

**Not tested.** One G (the size ripple, where R is first order), network-intrinsic curvature, the continuum limit, r → 0.

Files: src/exgc227c.py (engine, gate, run), src/exgc227c_score.py, results/EX-GC227/stageC_gate.json, stageC_r1.0/ and stageC_r0.5/records, stageC_score.json. Platform: Linux cloud, Python 3.13.18, numpy 2.5.3.

# Stage A: stopped at its gates. Neither cell rule gives a usable Dirac–Kähler fermion on the raw 4D random network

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

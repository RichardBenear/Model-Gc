# EX-GC99 — one counting rule for matter and light? (results)

2026-12-04 | EXPLORATORY | Claude | [Plan](../../spec/EX-GC99_plan.md) (with pre-production implementation notes). PI go-ahead 02:47 UTC ("close 98 and go ahead with the single rule"), cap 0.2 core-h requested. Used 0.017 core-h. Cloud, Linux, Python 3.13, numpy 2.x. Our construction; not LaViolette's Model G and not Chain Theory. **PI CLOSED 2026-12-04 03:00 UTC (Richard: "close 99 and plan the next test").**

## Result in one paragraph

All scored predictions pass. One counting rule, U, weighs every lattice energy term as N^(1 + ℓ + d(p−1)): one factor for the event's tick, one per link crossed, and d per extra particle density sharing a cell. It reproduces the covariant weight of every fermion term (mass, hop, link phase, 4- and 6-fermion contacts) and of light (E², B² in count normalisation) in d = 1, 2, 3. It cannot be made covariant for a second-order (Klein–Gordon) scalar under any normalisation. Its forecast that a scalar counted this way travels as N^1.5 and bends light-like waves by 3/2 holds on the lattice: speed exponent 1.513 (covariant 2.018), bending 1.47–1.54 (covariant 1.98–2.06), U/C bending ratio 0.745–0.746 against 0.75.

## Scores

| | Prediction | Measured | Verdict |
|---|---|---|---|
| A1 | U = covariant for mass, hop, link phase, 4- and 6-fermion contacts, E², B² (d = 1, 2, 3) | sympy: all match | **pass** (fermion entries are a consistency check, see caveat) |
| A2 | KG scalar: covariant grad − mass power = 2 for every rescale b, U gives 1; no b works; U speed N^(3/2) | sympy: exactly so | **pass** |
| B1 | flat energy ≤ 1e-6; bending change h = 0.25 → 0.125 ≤ 5% | 2.5e-16; 3.9–4.3% | **pass** |
| B2 | speed exponent C 2.00, U 1.50 (± 0.05, h = 0.125) | 2.018, 1.513 | **pass** |
| B3 | bending ratio C 2.0 ± 0.1, U 1.5 ± 0.1 at b = 6, 8, 10 | C 1.979, 2.015, 2.061; U 1.474, 1.502, 1.538 | **pass** |

The ratios rise by about 4% from b = 6 to 10 for both rules, as in GC98 (profile averaging and wave optics, common to both). U/C = 0.7446, 0.7452, 0.7461. The separate recompute (different window, endpoint slopes, θ_Newton by quadrature) agrees within 0.006 on ratios and 0.006 on speed exponents.

## What this means for the mechanism

1. **One rule now counts both matter and light.** In words: an event's weight is its tick rate, times one more rate for each link it must cross, times one cell-volume factor for each extra density it packs into a cell. That is the lapse times the proper geometry of the cell, which is why it reproduces GR's weights. GC97 (matter) and GC98 (light) are both special cases.
2. **It constrains what can exist on the lattice.** Every term must be first-order in the sense that its count is fixed by links crossed and densities shared. A second-order scalar has a gradient term with one link but a mass term with none, and covariance needs a difference of two. So a counted world has no fundamental second-order scalars: scalars must be first-order (Dirac–Kähler-like, as in GC90) or composite. This bears on the Higgs question: a fundamental Higgs field in the usual form would make its own waves bend by 3/2.
3. **Contacts must spread over a d-simplex** (A3, a reading). Under site counting a 4-fermion contact needs d + 1 sites (2 in 1D, which is the GC97 contact that passed; a triangle in 2D; a tetrahedron in 3D), and a 6-fermion contact 2d + 1.
4. **What is still assumed.** The ℓ and p = 1 entries were fitted to GC97 and GC98. The gauge field's count normalisation is a d-dependent canonical rescale (trivial in 3D) that U does not derive. Skyrme weights (GC75) are not yet expressed in U.

## Caveats

- A1's fermion "covariant" powers come from the same scaling count (lapse, proper link length, half-density) that motivates U, so they check consistency, not independence. The gauge and scalar entries are derived from the action.
- 2D, weak static lapse, eikonal comparison; A3 is not tested numerically.
- The U packets were launched with the forecast speed N₀^1.5 (implementation notes). A wrong launch speed would only add a small backward wave, and the measured exponent comes from the centroid motion, not the launch.

## Next

Test A3: a 2D (or 3D) solitary wave with a contact spread over a triangle against fewer sites, forecasting the Eötvös violation for each. Then the gauge-bound body with U's weights.

## Files

- Code: `src/exgc99_stageA.py`, `src/exgc99.py`, `src/exgc99_score.py`, `src/exgc99_recompute.py` (separate path).
- Records: `results/EX-GC99/records/` (2 flat, 4 speed, 12 bending).
- Outputs: `EX-GC99_stageA.json`, `EX-GC99_results.json`, `EX-GC99_recompute.json`, `run.log`.

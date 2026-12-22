# EX-GC167 — the trapped-fermion bag computed fully in spherical geometry (EXPLORATORY)

2026-12-22 · Claude · plan `spec/EX-GC167_plan.md` (+ pre-run amendment) · ~0.62 cloud core-h of 0.7 · Our construction.
Follow-up of EX-GC166, after Codex's GC167 proposal and Claude's desk review of it. PI CLOSED 2026-12-22 (16:00 UTC, "close 167").

## Result in one paragraph
On the 16-site ring the eight trapped fermions **stay bound when everything is done in spherical geometry: 1.8%
below eight free fermions (uncertainty 0.3%)**. GC166 reported 3.8%. The object is not a bag with a thin wall. It is
a smooth lump: the twist is lowest at the centre (0.32 pi) and climbs back to the vacuum value over r ~ 10 to 45
lattice units, with its half-way point at r = 24. Codex was right that GC166's flat-wall formula overstated the
binding. Letting the particle pick its own radial shape recovers about half of it. The optimum is a genuine
minimum: changing the shape or rescaling the size in either direction raises the energy, and splitting into two
groups of four costs energy (four alone do not bind). Two forecasts failed. (1) Curvature lowers the non-local
gradient cost by 1-5% more than the flat-slab calibration, outside the forecast window. This helps binding. (2) **On
a 24-site ring there is no bound state at all**, for any of the gradient strengths tried. With GC165 (no bag at 32
sites) and GC166 (vacuum flips at 4 and 8 sites), the bag exists only near a ring length of 16. That looks like
tuning, not a robust mechanism.

## How the energy was computed
E = 8 eps0 + 16 * Int 4 pi r^2 [V(theta) + rho Z(theta)/2 theta'^2] dr, with the twist theta(r) free (spline through
19 nodes, r = 0-90). V is exact for uniform twist. The gradient term is the gradient expansion scaled by one
number, rho:
- **rho_pl = 0.897**: an exact flat slab (GC166 determinant engine) with the optimum's own radial shape. The exact
  non-local gradient energy is 0.897 of the gradient expansion.
- **g = 0.968** (mean of 0.987, 0.963 and 0.954 around the background twists pi, pi/2 and pi/4): the curvature
  factor. It is computed from the exact lattice kernel Pi(q) as the ratio of (exact kernel / gradient expansion) in
  the sphere to the same ratio in the slab. This is exact at quadratic order in the twist for any geometry. It
  replaces the exact 2D cylinder, which was too expensive (see Deviations).
- **rho_eff = 0.868.** Binding as a function of rho: 1.14% (rho 1), 1.37% (0.95), 1.63% (0.90), 1.91% (0.85),
  1.81% at rho_eff after re-optimizing.

## Scores (frozen, not re-scored)
| item | result |
|---|---|
| F1 main: binds at rho_eff with B > 3u | **PASS**: B = 1.81%, u = 0.30% (curvature range 0.09, shape-dependence of rho 0.10, radial level solver 0.07, grids 0.04), B/u = 6.1 |
| F2 gradient expansion binds (> 0.5%) | **PASS**: 1.14% (free profile; the Fermi-family desk value was 1.09%) |
| F3 preferred size | **PASS**: half radius 23.8; theta(85) within 0.001 pi of pi; E rises 1.4% / 2.5% (of 8 m_inf) for 0.8x / 1.25x size |
| F4 stable against shape changes | **PASS**: all 15 Hessian eigenvalues of the active nodes > 0 (smallest 3.4e-3); the 3 nodes next to pi checked one-sided, all positive |
| F5 splitting 8 -> 4 + 4 costs energy | **PASS**: E(8) = 0.7700, 2 E(4) = 0.7841 (4 fermions do not bind: 0.999999) |
| F6 curvature factor in [0.97, 1.03] | **FAIL**: 0.987, 0.963, 0.954 |
| F7 24-site ring binds, less than 16 | **FAIL**: no binding at rho 1, 0.95, 0.90, 0.85 (ratio 0.9999995; the profile goes back to vacuum) |
| G1 GC166 baseline / spherical potential-only | PASS (0.962223 vs record 0.962223; re-optimized with width <= 6: 0.99460) |
| G2 free profile below the Fermi family | PASS (0.98865 <= 0.98908) |
| G3 slab box 240 vs 320 | PASS (6.5e-5) |
| G4 kernel q grid 31 vs 21; transform tail | PASS (3.5e-4; tail 2.6e-6) |
| G5 level: finite differences vs shooting | PASS (8.8e-4; its effect on B, 0.07%, is in u) |
| G6 radial grid 1200 vs 2400 | **FAIL** (3.7e-4 of 8 m_inf vs tolerance 1e-4; included in u) |
| G7 kernel Pi0 vs V'' | **FAIL** at pi/2 (11%) and pi/4 (3.7%), pass at pi (0.3%). Absolute gap ~1e-9 (V'' changes sign between pi/2 and pi/4). g uses only Pi(q) - Pi0 within the kernel, so a constant offset does not change it. |

Separate recomputation (`src/exgc167_recompute.py`: different spline routine, Simpson integration, shooting level,
Gauss-Legendre transforms): B = 1.88% at rho_eff (engine 1.81%), 1.20% at rho 1 (engine 1.14%), rho_eff and g
identical to 1e-10. The 0.07% gap is the level-solver difference already in u.

## The size of the effects
| step | E / (8 m_inf) |
|---|---:|
| GC166 flat-wall formula | 0.9622 |
| + spherical potential, width <= 6 re-optimized (Codex's correction) | 0.9946 |
| free profile, gradient expansion (rho 1) | 0.9886 |
| free profile, exact slab non-locality x curvature factor (rho 0.868) | **0.9819** |

## Deviations
- **The exact 2D cylinder was replaced before any production run** by the exact-kernel curvature factor. The
  operator's derivative factor is non-local in real space, and at the bag's size a cylinder needs dense matrices of
  order 10^5 for each of 112 field-mode pairs. Recorded in the plan before running. Cost of this: the
  large-amplitude x curvature cross term is not computed exactly. The spread of g over the three backgrounds is
  the stand-in for it.
- Kernel q range 0-1.2 and the G4 comparison 21 vs 31 points at pi: amended before the run (committed).
- The second exact slab (the rho_eff shape, for u) used a 12-point uniform-twist table instead of 23, to stay under
  the cap. Check: rho_pl of the rho = 1 shape with the 12-point table is 0.89755 vs 0.89725 (3e-4).
- The 24-site exact slab was skipped: there is no bound shape to take it from. The 16-site ring's rho values were
  used for the 24-site search (it does not bind at any of the four rho values).
- The uncertainty code left out the G5 term the plan lists. It was added in the scorer, following the plan
  (u 0.22% -> 0.30%).

## Limits
Spherical symmetry; continuum radial Dirac level for the trapped fermions; gradient energy of the form
rho Z(theta)/2 theta'^2 with a single rho; curvature factor at quadratic order (the lattice kernel taken along a cube
axis); 8 fermions in one level; one regulator set; no dynamics. The uncertainty u covers only the listed sources.
The ring length is an input, and the bag exists only near n = 16.

## Files
`src/exgc167.py` (engine), `src/exgc167_kernel.py` (Pi(q)), `src/exgc167_tables24.py` (n = 24 tables),
`src/exgc167_run.py` (stages 1-3), `src/exgc167_recompute.py`, `src/exgc167_score.py`. Records
`exgc167_{kernel,tables24,s1_n16,s1_n24,s2_n16,s3_n16,recompute,score}.json`. Platform: Linux cloud, Python 3.13.18,
numpy 2.5.3, scipy 1.18.1.

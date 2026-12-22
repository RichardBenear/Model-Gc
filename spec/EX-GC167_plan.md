# EX-GC167 plan — does the trapped-fermion bag stay bound in spherical geometry?

2026-12-22 · EXPLORATORY · Claude runs · cap 0.7 cloud core-h · go-ahead: Richard, 2026-12-22 15:20 UTC, "Go ahead
with the merged / exact-cylinder plan and you can use 0.7 c-hrs" · Our construction.
Origin: Codex's GC167 proposal (spherical potential correction cuts GC166's 3.78% binding to ~0.5%) and Claude's desk
review of it (same thread, 2026-12-22 ~15:15 UTC).

## Question
GC166 found 8 trapped fermions bound by 3.78% on the 16-site ring, using a flat-wall (thin-wall) formula for a "wall"
whose 10-90% thickness (26.4) exceeds the radius (24.5). Computed fully in spherical geometry, with the particle
free to choose its own radial shape, is it still bound, by more than the uncertainty of the vacuum-energy treatment?

## What the desk review already found (seen before this plan; not scored)
- Spherical local potential instead of the flat-wall formula: +3.43 (Codex +3.28) of free = 100; re-optimized with
  wall width <= 6: 99.46 (potential only) / 99.56 (plus gradient curvature).
- The flat-wall tension turns negative for widths >= 8-10 (dividing-surface artifact when the interior is not
  vacuum), so the thin-wall formula must not be extended. It is not used anywhere in this study.
- Fermi profiles, fully spherical, re-optimized over (R, w, theta_c): gradient expansion 98.9 (w 10-12, R 17-21);
  local potential + exact flat-wall gradient part 97.9 (w 12). Exact gradient part = 0.89-0.94 of the gradient
  expansion for flat walls of width 6-12.
- The exact kernel Pi(q) around theta = pi falls well below Pi0 + Z q^2 already at q ~ 0.2 (ratio 0.84), which is the
  likely source of the 0.89-0.94.

## Change from the review's proposal (decided before any production run)
The review proposed testing curvature on an exact 2D cylinder. Building it: the operator's derivative factor
b(p) = (e^{ip} - 1)/sqrt((2 + cos p)/3) is non-local in real space (dense along each row), and at the physical size
(radius ~20, width ~10, correlation length 1/m ~ 10) a cylinder needs a box ~160 x 160, i.e. dense matrices of
~10^5 per ring mode and field (112 of them, times transverse nodes). That is far beyond the cap. **Replacement
(exact, cheap):** the curvature-nonlocality question is answered at quadratic order in the twist by the exact
lattice kernel Pi(q), which holds for any geometry: compare the exact-kernel / gradient-expansion ratio of the
gradient energy for the spherical profile with the same ratio for a flat slab with the same radial shape. The large-
amplitude part is taken from an exact flat slab with that shape (GC166 engine). Limitation stated in the note: the
cross term (large amplitude x curvature) is not computed exactly.

## Method
Model, fields and parameters exactly as GC166 (ring hop t = 0.5, PV set B 1.2/1.5/1.8 paired, weights as before).
1. **Free radial profile.** theta(r) = cubic spline through node values at r_k = 0, 5, ..., 90 (19 nodes), clamped
   theta'(0) = theta'(90) = 0, theta = pi beyond 90, each node in [pi/64, pi] (logistic map). Energy
   E_rho[theta] = N eps0[theta] + n * Int 4 pi r^2 [V(theta) - V(pi) + rho * Z(theta)/2 theta'^2] dr,
   V closed form, Z gradient-expansion stiffness (GC166 tables), eps0 = lowest radial Dirac level (GC165/166 finite
   differences, mass 2t sin(theta/2n)). Minimized by L-BFGS-B from the best Fermi-family start, for
   rho in {1, 0.95, 0.90, 0.85}. Free reference N m_inf.
2. **Exact flat slab with the optimum's shape** (rho = 1 optimum and rho_eff optimum): theta(|x|) on a periodic line,
   Lx = 240 (G3: 320). Exact gradient part = W_slab - Sum_x V_local(theta(x)) (GC166 determinant engine; V_local from
   the same determinant, uniform profiles, spline in theta). rho_pl = that / Sum_x Z/2 theta'^2.
3. **Exact kernel geometry factor.** Pi(q; theta0) on q in [0, 1.2] (31 points, Gauss-Legendre in q; G4: 21 points
   at theta0 = pi),
   backgrounds theta0 in {pi, pi/2, pi/4}, n = 16. For the optimum profile's deviation from pi,
   r_sph = Int d^3q (Pi - Pi0) |dth(q)|^2 / Int d^3q Z q^2 |dth(q)|^2 (radial Fourier transform), r_pl the same with
   the 1D transform of theta(|x|). Geometry factor g = r_sph / r_pl at each background.
   **rho_eff = rho_pl * g_mean** (mean over the three backgrounds; their range enters u).
4. **Main value:** E at rho_eff, re-optimized (free profile). **Uncertainty u** = |B(rho_pl * g_max) -
   B(rho_pl * g_min)| / 2 over the three backgrounds + |B(rho_pl from rho=1 shape) - B(rho_pl from rho_eff shape)|
   + numerical gate spreads (G3-G6). B = 1 - E/(N m_inf).
5. **Stability:** Hessian of E_rho_eff in the 19 node values (finite differences) and d^2E/d lambda^2 for
   theta(r) -> theta(r/lambda) at lambda = 1.
6. **Fission:** E(N = 4) re-optimized at rho_eff; compare 2 E(4) with E(8).
7. **Second ring n = 24:** Z(theta) and V tables with set B (GC166 Stage A code), rho_pl from an exact slab of the
   n = 24 rho = 1 optimum shape (no kernel factor; g from n = 16 applied, stated), N = 8 free-profile optimum.

## Frozen forecasts
- **F1 (main):** n = 16, N = 8 binds at rho_eff with B > 3u. Forecast value B ~ 1.5-2%, u ~ 0.3% (pass, not confident).
- **F2:** gradient-expansion optimum (rho = 1) binds (B > 0.5%); forecast ~1.1-1.3% (free profile >= Fermi family).
- **F3 (preferred size):** at rho_eff the optimum is interior: half-point radius < 60, profile reaches pi before
  r = 90 (|theta(85) - pi| < 0.01 pi), and E rises by > 1e-4 N m_inf under lambda = 0.8 and 1.25 rescalings.
- **F4 (stability):** all Hessian eigenvalues of E in the node values > 0 at the rho_eff optimum.
- **F5 (fission):** E(8) < 2 E(4) at rho_eff (forecast pass, since 4 alone was unbound in GC166).
- **F6 (curvature):** g within [0.97, 1.03] at all three backgrounds.
- **F7 (second ring):** n = 24, N = 8 binds at its rho_eff, but by less than n = 16 (n = 32 did not bind in GC165).

## Gates
- **G1:** GC166 baseline from records: thin-wall E/(8 m_inf) = 0.96222 (+-1e-5); desk Fermi spherical V-only 99.46.
- **G2:** free profile at rho = 1 not above the Fermi-family spherical scan optimum (98.91) + 1e-5.
- **G3:** slab Lx 240 vs 320: rho_pl within 1e-3 relative.
- **G4:** kernel q grid 31 vs 21 points (theta0 = pi): r_sph and r_pl within 1e-3 relative; the profile's
  transform at q = 1.2 below 1e-4 of its peak.
- **G5:** eps0 finite differences vs shooting at the rho_eff optimum: 1e-3 relative.
- **G6:** radial grid 1200 vs 2400 points: E within 1e-4 N m_inf.
- **G7:** Pi0(theta0) vs V''(theta0) from the closed form: 1e-2 relative (checked in development at pi: 3.937e-8 vs
  3.949e-8).

## Approximations (stated in the note)
Continuum radial Dirac level; spherical symmetry; gradient energy form Z(theta)/2 theta'^2 scaled by one number
rho_eff (amplitude-dependent non-locality only through rho_pl of the actual shape); kernel geometry factor at
quadratic order around three backgrounds; lattice kernel Pi(q) taken along a cube axis (anisotropy ignored); no
dynamics.

## Cost
Kernel 3 x 31 q x ~4.2 s ~ 0.11 core-h (+ G4 0.03); n = 24 tables ~0.08; slabs ~0.05; profile optimizations
~0.1. Total ~0.4 core-h; stop at 0.65.

## Prior-work check
- Question: is GC166's bag still bound when computed fully in spherical geometry with a free radial profile?
- Searches: `--search bag wall`, `thin wall`, `curvature`, `Tolman`, `derivative expansion`, `cylinder`,
  `self-consistent`, `bound state` (plus Codex's: bag, wall tension, twist, confinement).
- Closest: EX-GC166 (exact flat walls, 3.78%, thin-wall form); EX-GC165 (gradient-expansion radial functional, 3.8%,
  wall ~3); EX-GC164 (vacuum picks twist pi, mass ~pi t/n); GC39B (geometry confines but no discrete masses);
  GC38B (Tolman, unrelated: temperature).
- New: fully spherical free profile; exact flat slab of the actual shape; exact-kernel curvature factor.
- Existing data: partly (desk review numbers above).
- Direction: decides whether the bag line continues to inertia/gravity tests or stops.
- Class: extension (robustness check). Recommendation: run.

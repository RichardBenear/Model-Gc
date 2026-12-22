# EX-GC164 plan — mass from an internal ring with a vacuum-selected twist (Heim / Hosotani screen)

2026-12-22 · EXPLORATORY · Claude runs · cap 0.5 cloud core-h (Richard, 2026-12-22 00:36 UTC: "I'm inclined to have
you run the quick desk screen first ... Compute cap of 0.5 core-hour.") · Our construction.

Origin: Claude's review of Heim theory (Auerbach and von Ludwiger 1992) in the project thread "Mine Heim theory for
vacuum microstructure ideas". Heim's picture that mass is a cyclic internal exchange process, and that his extra
coordinates are not yardstick coordinates, is translated into a lattice question. Heim's equations are not used.

## Question
If every 4D cell carries an internal ring of n states (not a spatial direction), does the counted fermion vacuum,
with its signed Pauli-Villars (PV) regulators, choose a twist theta around the ring that removes the massless mode,
so that the light fermion gets a mass with no added attraction (unlike EX-GC159 P20/P25)? And does that mass fall
universally under the counting rules?

## Model (flat, uniform, Euclidean, per 4D cell and per ring site)
- 4D operator: P20's flat Whitney form operator, D(p) = sum_mu d(p_mu), d(p) = 6(1-cos p)/(2+cos p); 16 components =
  8 conjugate pairs, so each field contributes -8 <ln(D + |mu|^2)> per mode. A chiral (complex) mass mu = m + i m' Gamma
  enters as |mu|^2 because the form parity Gamma anticommutes with the massless operator.
- Ring (n sites, link phase theta/n, k_j = (2 pi j + theta)/n). Three ring hop structures:
  - **W (main, deconstructed derivative):** mu_j = M + t(1 - e^{i k_j}); light field M = 0 gives masses 2t|sin(k_j/2)|.
  - **naive:** |mu_j|^2 = M^2 + t^2 sin^2 k_j (light field only).
  - **hop (control):** mu_j = t e^{i k_j}, |mu_j| = t for all j.
- Fields: light field (M = 0, weight +1) plus three PV fields with bare masses M_r and weights fixed by
  STr 1 = STr M^2 = STr M^4 = 0 including the light field (sets A = (0.4, 0.5, 0.6) and A/2 = (0.2, 0.25, 0.3); weights
  1, -5, +5.818, -1.818 for both). **Paired:** each PV field averaged over +M_r and -M_r (GC152-153 rule).
- V(theta) = -(8/n) sum_fields c sum_j <L(S + |mu_j|^2)> with L the exact 4th-direction average and S the 3D sum,
  3D Gauss-Legendre with P20's p = pi u^2 map. Report Delta(theta) = V(theta) - V(0) on a 64-point theta grid.
- Grid: t in {0.5, 1}; n in {2, 3, 4, 6, 8, 12, 16, 24, 32}; ring circumference L = n/t lattice units.

## Frozen forecasts
- **F1** (W, light only): minimum at theta = pi for every n, t; no other local minimum. (Exact: the ring product gives
  sum_j ln|a - b e^{ik_j}|^2 = const + ln|1 - r^n e^{i theta}|^2 with 0 < r < 1.)
- **F2** (naive, light only): minimum at pi for even n and at pi/2 (mod pi) for odd n.
- **F3** (hop control): |Delta(theta)| <= 1e-12 relative to |V(0)|.
- **F4** (main, W with paired PV, both sets, both t, all n): V(pi) < V(0) and the minimum is at pi. Basis: the 5D
  continuum estimate R_c(L) = sum_{m odd} m^-5 sum_i c_i (M_i L m)^2 K_2(M_i L m)/2 / sum_{m odd} m^-5 is positive for
  all L (computed before the run: 5e-5 at L = 0.5, 0.46 at L = 16 for set A, -> 1).
- **F4b** (size): the suppression ratio R = Delta_paired(pi)/Delta_light(pi) lies within a factor 2 of R_c(L) for
  L >= 4. (Unscored below L = 4, where the ring is not continuum-like.)
- **F5** (equivalence principle, P20's uniform clock deformation N = e^{3v}, flat 4D cell): lightest ring mode at the
  minimum (n = 32, t = 1, m = 2 sin(pi/64)). If ring hops carry weight N (own fixed internal geometry), clock
  derivative / kinetic mass = 1 within 1%; if they carry weight N^2 (counted like a spatial link), = 2 within 2%.

## Gates and recompute
- **G1** main path (explicit mode sum) vs closed form ln|1 - r^n e^{i theta}|^2 (separate script, same quadrature) agree
  to 1e-9 relative on Delta(pi).
- **G2** quadrature: Gauss-Legendre orders 48 vs 64 agree to 1e-3 relative on Delta(pi) for the light W field at
  n = 32, t = 1 (hardest infrared case). Report convergence in the note; if it fails, raise the order and record it.
- **G3** independent 4D path: uniform midpoint sum over all four momenta (no analytic 4th direction, box 40^4) for
  n <= 8, t = 1, agrees with the main path to 2% on Delta(pi).

## Diagnostics (unscored)
Unpaired +M and -M regulator sets (odd-in-mass effect, including the theta -> theta + pi shift when M > t and n odd);
mass at the minimum; curvature V''(pi) (sets the mass of the new holonomy scalar, whose spatial stiffness is not
computed here).

## Not tested
Localized particles, the holonomy field's own dynamics or stiffness, how t and n would be fixed by counting rules,
random substrates, curved backgrounds. A pass shows only that the signed vacuum selects a massive twist on a ring we
supplied; t and n are inputs and set the mass scale (~pi t / n).

## Prior-work check
- Question: does the signed CVM vacuum pick a twist on an internal ring that gives the fermion a mass, and does it fall universally?
- Searches run: `--search` holonomy, kaluza, Hosotani, internal, condensate, twist, antiperiodic, "extra dimension", ring, flux, "Wilson line", P20; `grep -ril hosotani|kaluza|holonomy results spec archive docs` (only GC101's plaquette holonomy counting).
- Closest earlier studies: EX-GC159 P20 (mass needs an added attraction above g_c 0.717, unsigned determinant); P25 (signed vacuum gives a gap only with a supplied contact and new regulator rule, g_c ~36.5); GC160/P26 (torsion feedback 1/8-0.24 of what is needed); GC07 (Gc3 clocked particle's internal oscillation grew and destroyed it); GC97/99/101 (counting weights: mass N, hop N^2, U-geometric = lapse x proper geometry).
- What is new: an internal non-spatial cycle with a classically free twist; no added interaction; signed paired PV regulators on the ring.
- Could existing data answer it? no.
- Would the result change direction? Yes: a robust pass makes "mass from internal circulation" a candidate route for open question 1 (then: what fixes t and n, localized states); a fail removes it cheaply.
- Class: discovery (screen). Recommendation: run.

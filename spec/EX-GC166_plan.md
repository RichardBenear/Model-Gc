# EX-GC166 plan — firm up the trapped-fermion bag (heavier regulators, exact walls)

2026-12-22 · EXPLORATORY · Claude runs · cap 1 cloud core-h (default exploratory cap is 2) · go-ahead: Richard,
2026-12-22 02:01 UTC, "go ahead with the next steps" (after EX-GC165) · Our construction.

## Question
EX-GC165 found eight trapped fermions binding by 3.8% on a 16-site ring, but with three weaknesses: (1) the regulator
fields were lighter than the ring's own modes, which made the twist stiffness negative on small rings; (2) the wall
energy used a gradient expansion that is poor at the wall; (3) the interior twist hit the edge of the table (pi/16).
Does binding survive when all three are fixed?

## Changes from EX-GC165
1. **Regulators heavier than every ring mode.** Ring hop t = 0.5 (ring masses <= 2t = 1), PV set B = (1.2, 1.5, 1.8),
   weights from STr 1 = STr M^2 = STr M^4 = 0 with the massless light field (1, -5, +5.818, -1.818, as before since
   the ratios are equal), paired +M/-M. Rings n = 4, 8, 16 (m_inf = sin(pi/2n) = 0.383, 0.195, 0.098).
2. **Exact wall energy.** For a planar slab theta(x) = pi - (pi - theta_in) f(x), f = 1/(1 + exp((|x| - R')/w)) in a
   periodic box Lx = 96, R' = 24, the vacuum energy per transverse cell is computed from the full fermion determinant:
   each ring mode j and field decouple; the 16-component Whitney operator splits into four 4-component copies (x and
   y form modes; transverse momenta enter as one constant generator of size sqrt(S_perp)); ln|det| of the 4 Lx
   matrix, averaged over S_perp (Chebyshev interpolation in S_perp, integrated over the 3D symmetric node set). Wall
   tension per ring site sigma = [W(slab) - W(pi) - 2 R' DeltaV(theta_in)]/2 (dividing surface at |x| = R').
   Gradient-expansion tension sigma_GE from Z(theta) and V(theta) of the same model, same definition.
   Table: w in {1, 1.5, 2, 3, 4, 6}, theta_in/pi in {1/64, 1/32, 1/16, 1/8, 1/4, 1/2, 3/4}.
3. **Bag energy (thin-wall form, both tensions):** E(N) = N eps0 + n [4 pi R^2 sigma(w, theta_in) +
   (4 pi/3) R^3 DeltaV(theta_in)], eps0 as in EX-GC165 (radial Dirac, m(r) = 2t sin(theta(r)/2n), finite differences),
   minimized over R (continuous) and the (w, theta_in) table (bilinear interpolation in w, ln theta_in).
   N in {1, 2, 4, 8}. Free reference N m_inf.

## Frozen forecasts
- **H1:** Z(pi) > 0 for n = 4, 8, 16 with set B and t = 0.5.
- **H2:** the exact tension is below the gradient-expansion tension for every table entry with w <= 3.
- **H3 (main):** with exact tensions, N = 8 binds (E < 8 m_inf (1 - 1e-3)) on at least two of the three rings.
- **H4:** binding fraction with exact tension >= with sigma_GE (same thin-wall form) wherever both bind or either does.
- **H5 (validity):** each bound optimum has R >= 3 and R >= 2w; otherwise reported unresolved.
Diagnostic (unscored): optimum theta_in; comparison with the EX-GC165 radial gradient-expansion functional.

## Gates
- **G1:** uniform-theta exact determinant vs closed-form V: V(pi/2) - V(pi) agrees to 1e-4 relative (n 4, 8).
- **G2:** gentle slab (w = 8, theta_in = 0.9 pi): exact vs gradient-expansion slab energy within 2%.
- **G3:** the opposite Gamma sector gives the same ln|det| (1e-10).
- **G4:** Lx 96 vs 128 for (n 8, w 2, theta_in pi/8): sigma within 1e-3 relative.
- **G5:** S_perp interpolation, 16 vs 24 Chebyshev nodes: sigma within 1e-4 relative at the same point.
- **G6:** eps0 finite differences vs shooting (as EX-GC165 G4) at one bound optimum: 1e-3.

## Approximations
Thin-wall planar tension used for a curved wall (R/w is only ~3-5); continuum radial Dirac for the trapped level;
complex-mass phase gradient neglected in the level; spherical symmetry; no dynamics. The vacuum part is now exact up
to the planar-wall approximation.

## Prior-work check
- Question: does EX-GC165's self-held bag survive with physical regulators and an exact wall energy?
- Searches: as EX-GC165 (bag, bound state, soliton, Q-ball, confinement, domain wall, self-consistent) plus "wall
  tension", "determinant"; closest: EX-GC165 (this is its follow-up), EX-GC164, GC39B, GC97/100, P20.
- New: exact determinant wall energy; regulators above the ring spectrum. Existing data: no.
- Class: extension (robustness of a new result). Recommendation: run.

## Pre-run implementation addendum (2026-12-22, committed before any production run)
Found while building the engine (verification only, no production numbers seen):
1. **Exact transverse reduction replaces the Chebyshev interpolation in S_perp.** For the 4-component form
   D(s) = [[mu, A], [-A^dag, mu*]], A = [[B, s], [-s, B^dag]], one has D(s)^dag D(s) = D(0)^dag D(0) + s^2 exactly
   (checked to 4e-14), and D(0) splits into two 2Lx blocks [[mu, B], [-B^dag, mu*]] and the same with B^dag. So
   ln|det D| = 1/2 sum_i ln(lambda_i + S_perp) with lambda_i the eigenvalues at S_perp = 0; the S_perp average uses
   E4.nodes3(32) via a tabulated g1(lambda) = <ln(lambda + S)> (cubic spline in ln lambda, error <= 1.3e-10 per
   eigenvalue). The plan's Chebyshev interpolation would converge badly near the light field's tiny interior gap.
2. **Gate G5 becomes** a transverse-order check: sigma with nodes3(32) vs nodes3(48) within 1e-4 relative at
   (n 8, w 2, theta_in pi/8). **Gate G3** compares the two blocks (B and B^dag): same sum ln(lambda + S) to 1e-10
   (they are the analogue of the opposite sector); production uses block 1 twice.
3. **Box: Lx = 160** (not 96), R' = 24, so the w = 6 tail at the box edge is e^-9.3; G4 compares Lx 160 vs 224.
4. Engine verification: for a small sinusoidal twist the exact determinant reproduces the EX-GC165 kernel Pi(q) to
   ~1e-6 relative (one field and mode, two cases), so exact and gradient-expansion energies share one model.
5. sigma_GE uses the same lattice sites and profile: sum_x [Z(theta)/2 theta'(x)^2 + V(theta) - V(pi)] with analytic
   theta', Z from the kernel on theta in pi x {1, 7/8, 3/4, 5/8, 1/2, 3/8, 1/4, 1/8, 1/16, 1/32, 1/64} (cubic spline,
   Grid(128, 32)), V from the closed form (grid4). The exact sigma uses V(theta_in) and V(pi) from the same
   determinant code (uniform profiles). G1 compares that determinant V(pi/2) - V(pi) with the closed form.
6. Bag: eps0 tabulated on 60 geometric R values in [1.5, 80] at each table (w, theta_in) node; E minimised over R by
   spline per node; then refined by Nelder-Mead in (R, w, ln theta_in) with sigma bilinear in (w, ln theta_in)
   (clamped to the table) and eps0 computed directly. Scores use the refined optimum; node optimum also reported.

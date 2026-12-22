# EX-GC165 plan — can fermions trapped in a region of opposite twist make a self-held particle?

2026-12-22 · EXPLORATORY · Claude runs · cap 0.5 cloud core-h (default exploratory cap is 2) · go-ahead: Richard,
2026-12-22 01:06 UTC, "Go ahead with the GC165 test" · Our construction. Follows EX-GC164 (merged, PR 220).

## Question
EX-GC164 found that the counted vacuum on an internal ring prefers the half-turn twist (theta = pi), which makes every
fermion massive. If the twist is a field theta(x), a region where theta is near 0 has a (nearly) massless ring mode.
Can a few fermions trapped there pay for that region's cost, so that the vacuum holds a localized particle together
with no supplied attraction, potential or size? (Friedberg-Lee-type non-topological soliton; the integer here is the
trapped fermion number.)

## Model
Same as EX-GC164: P20's flat Whitney 4D operator, ring of n sites with deconstructed hop mu_j = M + t(1 - e^{i k_j}),
k_j = (2 pi j + theta)/n, light field (M = 0, weight 1) plus set A PV fields (0.4, 0.5, 0.6; weights -5, +5.818,
-1.818) paired +M/-M. All energies per ring site unless stated; per cell = n times.

**Stage 0: twist stiffness.** No bare kinetic term for theta is added; its stiffness is induced by the same vacuum.
For theta(x) = theta0 + eps cos(q x) (q along one axis), the energy per cell per ring site is (eps^2/4) Pi(q) with
(derived in closed form, each field and ring mode j; mu = (mu1, mu2), primes = d/dtheta, Delta = D + |mu|^2):

Pi(q) = -16 < mu.mu'' / Delta > + 16 < [ (mu.mu')^2 - (mu x mu')^2 - B (|mu'|^2) ] / (Delta Delta') >,
B = Re[b(p_x) b*(p_x+q)] + S_perp, b(p) = (e^{ip}-1)/sqrt((2+cos p)/3), Delta' at p_x + q.

Pi(0) must equal V''(theta0). The gradient coefficient Z(theta0) = lim (Pi(q) - Pi(0))/q^2 (small-q fit,
q = 0.01, 0.02, 0.04 with Richardson). Energy functional: n [ Z(theta)/2 |grad theta|^2 + V(theta) - V(pi) ].
Quadrature: p_x Gauss-Legendre on [-pi, pi] (order 256), perpendicular 3D symmetric nodes (order 48) as S_perp.
Theta grid: pi, 7pi/8, ..., pi/16 (Z near 0 may grow like a log; theta_in >= pi/16 enforced below).

**Stage 1: bag energy.** Spherical profile theta(r) = pi - (pi - theta_in)/(1 + exp((r - R)/w)). Trapped fermions in
the lightest ring mode (j = 0), mass profile m(r) = 2t sin(theta(r)/(2n)), continuum radial Dirac lowest level
(kappa = -1), eps0. Level degeneracy 8 (2 spin x 4 tastes of the Whitney operator). E(N) = N eps0 + 4 pi integral r^2
n[Z/2 theta'^2 + V(theta) - V(pi)] dr, minimized over (R, w, theta_in). Free reference: N m_inf, m_inf = 2t sin(pi/2n).
Grid: t = 1, n in {4, 8, 16, 32}, N in {1, 2, 4, 8}.

## Frozen forecasts
- **S0-F1:** Z(pi) > 0 with paired regulators for every n (the induced twist field is a normal, stable field).
- **S0-F2:** Z(theta) rises as theta decreases from pi to pi/16 (the light mode gets lighter), for every n.
- **S1-F3 (main):** for N = 8 a bound bag exists, E(8) < 8 m_inf (1 - 1e-3), for at least one tested n.
  (Low confidence: scaling says binding grows like N^(1/3) but the constants are unknown.)
- **S1-F4:** where binding exists, the binding fraction 1 - E/(N m_inf) increases with N.
- **S1-F5 (validity):** at each bound optimum R >= 2 and w >= 1 lattice units; otherwise that point is reported
  unresolved (gradient expansion and continuum Dirac not trusted below that).

## Gates and recompute
- **G1:** Pi(0) vs V''(theta0) from finite differences of the EX-GC164 ring energy (separate code path): 1e-5 relative.
- **G2:** Z at quadrature orders (256, 48) vs (384, 64): 1e-3 relative at theta = pi and pi/4.
- **G3:** recompute Pi(q) at sample points with explicit 16 x 16 Clifford matrices (Jordan-Wigner forms) instead of
  the closed form: 1e-10 relative.
- **G4:** eps0 by finite-difference radial diagonalization vs shooting: 1e-3 relative.

## Approximations (stated before the run)
Gradient expansion for the twist energy; continuum Dirac for the trapped level; the phase gradient of the complex
mass ignored in the trapped level; isotropic Z (measured along an axis); only the j = 0 mode trapped; Hartree level
(no fermion self-interaction beyond the twist). No time dynamics, no stability against non-spherical shapes, no
gravity test. A positive result would be a candidate particle to test next, not a demonstrated one.

## Prior-work check
- Question: can the vacuum's own twist field trap fermions into a localized massive object with no supplied attraction?
- Searches: `--search` bag, "bound state", Q-ball, confinement, nontopological, Gross-Neveu, self-consistent,
  "domain wall", soliton; grep for Friedberg/bag/Gross-Neveu in notes.
- Closest: GC39B (lapse binds a field, but a continuous mass family ending at a maximum mass); GC97/GC100 (1D/2D Dirac
  solitary waves held by a supplied contact interaction); GC12-14, GC75-96 (Skyrme knots: topological, classical field
  supplied); EX-GC159 P20 (uniform mass with added attraction); EX-GC164 (uniform twist choice).
- New: self-binding through a vacuum-induced field, quantized by trapped fermion number, no supplied interaction.
- Existing data: no. Direction change: yes, a bound bag would be the first self-held particle from the CVM vacuum.
- Class: discovery (screen). Recommendation: run.

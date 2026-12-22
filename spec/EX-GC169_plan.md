# EX-GC169 plan — does the vacuum-made bag weigh what it should? (+ regulator-shift band check)

2026-12-22 · EXPLORATORY · Claude runs · cap 1.3 cloud core-h · go-ahead: Richard, 2026-12-22 18:14 UTC, "go ahead
with the 1.3 c-hrs cap and add the optional check." · Our construction.

## Questions
- **A (weight).** Most of the bag's mass is energy stored by the vacuum in the reversed twist, and its binding energy
  is negative. Under the counting rules (GC37B, GC99, GC101: on-site mass and ring-hop terms one tick, weight N;
  spatial hops two-site coincidence, weight N^2), with the vacuum referred to the uniform vacuum at the same N
  (local normal ordering, GC86), does the bag's energy change under a uniform clock-rate change N = 1 + delta exactly
  as its energy says, dE/dN = E (passive weight = rest energy, no Nordtvedt-type gap)?
- **B (inertia, via von Laue).** In the continuum the counted energy obeys E_N[theta(r)] = N E_1[theta(N r)], so
  dE/dN at fixed profile = E + dE_1[theta(lambda r)]/dlambda: weight = energy if and only if the bag is stationary
  under rescaling (the von Laue / virial condition that also makes inertia = E for a static body). Report both
  terms; on the lattice the scaling identity is broken by the dispersion d(p) and by regulator- and ring-scale
  modes, which is what A measures.
- **C (regulator shift).** Do the ring-length band's edges move when the regulator masses are scaled (set B x 0.8
  and x 1.25)? If they move, the ring length is a coupling tied to the regulators, not a fundamental number.

## Method
Model, engine and bag functional as GC167/168 (t = 0.5, paired PV, free radial profile, rho fixed).
**Lapse-weighted ingredients (new code):** per field and ring mode the 4D Whitney determinant
<ln(N^2 |mu_j|^2 + N^4 S_space + d(p4))> (mass and ring hop weight N, three spatial directions N^2, Euclidean time
unweighted, so energies are per coordinate time):
- V_N(theta) from the closed-form ring product with S_eff = N^2 S_space + d(p4)/N^2 (the constant ln N^2 cancels in
  V_N(theta) - V_N(pi));
- Z_N(theta) from the GC165 kernel with masses x N, the x-derivative factor x N^2, transverse sum
  N^4 (d(py) + d(pz)) + d(pt) (2D symmetric nodes x 1D time nodes);
- trapped level eps_N = N^2 eps_fd(r, m(r)/N, m_inf/N) (radial Dirac with mass N m, kinetic N^2);
- free reference 8 N m_inf.
E_N[theta] = 8 eps_N + n Int 4 pi r^2 [V_N(theta) - V_N(pi) + rho Z_N(theta)/2 theta'^2] dr.
**A:** bags n = 12 and 14 (GC168 optima at rho = rho_pl(n) x 0.968). W = [E(1+delta) - E(1-delta)] / (2 delta E(1))
at fixed profile, delta = 0.01 and 0.02; split into fermion / potential / gradient parts; also with the profile
re-optimized at N = 0.98 and 1.02. Nordtvedt-type number eta = W - 1, and eta / (binding fraction).
**B:** S = dE_1[theta(lambda r)]/dlambda / E at lambda = 1 (central differences 0.99/1.01), and the continuum-identity
residual W - 1 - S.
**C:** PV set B x s, s in {0.8, 1.25}; rings n in {8, 10, 12, 14, 16, 18}; plus n = 10 with set B (fills GC168's gap).
For each: closed-form vacuum check (V(0) - V(pi) > 0, V''(pi) > 0, minimum at pi); if it passes, Z table
(GC166 stage A path) and the free-profile N = 8 search at rho = 0.868 (GC167's rho_eff, assumed for all sets) and
rho = 1. Band = rings with a bag (bound by > 1e-3).

## Frozen forecasts
- **A1:** |W - 1| <= 0.02 for both bags (the vacuum-made mass weighs its energy within 2%). Not confident: ring modes
  sit at the lattice scale (masses up to 2t = 1), where d(p) is far from p^2.
- **A2:** the fixed-profile and re-optimized W agree within 1e-3.
- **B1:** |S| <= 1e-3 (bag stationary under rescaling, as the optimizer should give).
- **B2:** the continuum identity residual |W - 1 - S| is what carries any A1 gap (reported, not scored beyond A1).
- **C1:** with lighter regulators (x 0.8) the lowest bound ring is shorter than with set B; with heavier (x 1.25) it is
  longer (the lower edge follows the regulator vacuum flip).
- **C2:** n = 10 with set B: vacuum ok and bound (the band is 10-16 rather than 12-16). Coin flip.

## Gates
- **G1:** at N = 1 the new V_N, Z_N reproduce the GC166/168 tables: V to 1e-6 relative over theta, Z(pi) to 1e-3.
- **G2:** free reference: eps_N for uniform mass equals N m_inf to 1e-6 relative (level solver scaling).
- **G3:** W from delta 0.01 vs 0.02 within 1e-3.
- **G4:** time-node order 20 vs 32 in Z_N at N = 1.02: 1e-4 relative (theta = pi/2, n = 12).
- **G5:** GC168 B for n = 12, 14 reproduced at N = 1 through the new energy (1e-4 absolute in B).

## Pre-run amendment (before any production run)
First timing: Z_N with 2D order 32 x time order 32 took ~50 s per theta under load (1.5 core-h for the planned
tables). Changed: 2D order 24, time order 20 (G4 compares time order 32); N = 1 uses the GC168 tables, the new code
recomputed at N = 1 only at theta = pi, pi/2 (G1); tables at N = 0.98 / 1.02 only for n = 12 (G3 on n = 12); the
re-optimized W (A2) uses N = 0.99 / 1.01. n = 10 with set B already failed the vacuum check in Part C's first job.

## Cost
A: Z_N tables, 2 rings x 5 N values x 11 theta x 4 q: ~0.3 core-h. C: up to 13 rings x (tables ~2 min + 2 searches
~2 min): ~0.6. Total ~0.9; stop at 1.25.

## Prior-work check
- Question: does a vacuum-made, bound object weigh its total energy under the counting rules?
- Searches: `--search Nordtvedt`, `equivalence principle`, `binding energy`, `passive`, `von Laue`, `regulator`.
- Closest: GC96 (EP for knots: active = passive = inertial to ~h^2, Laue inertia, couplings assumed); GC97/99/101
  (counting rule; on-site contacts break EP unless spread); GC164 (ring hop weight N gives universal fall 1.002 for a
  free massive fermion); GC85-86 (vacuum energy with LNO, tadpole); GC40-45 (lattice Nordtvedt eta nonzero for pair
  networks); GC167-168 (the bag).
- New: weight of an object whose mass is mostly counted-vacuum energy; band dependence on regulator masses.
- Existing data: no (all GC96 weights were for classical knots; GC164 only for a free fermion).
- Direction: A failing would mean vacuum-made mass does not gravitate universally under the counting rules (a real
  problem for the mechanism); C tells whether 16 / 12-16 is fundamental.
- Class: discovery (A), extension (C). Recommendation: run.

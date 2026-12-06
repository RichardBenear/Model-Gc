# EX-GC122 Stage 1b plan: a heavy test particle in 2+1 CDT, and why the naive version cannot work

2026-12-06 | EXPLORATORY, plan (not run) | Claude | Richard: "go ahead and plan stage 1b" (13:24 UTC). CVM, our construction. Engine: `src/exgc122_nb.py`, validated in Stages 1a–1a4 at k₀ = 4, T = 64, with about 10⁵ sweeps.

## Summary

Working the coupling out on paper changed the question. In CDT the slicing counts proper time, so the lapse is 1 everywhere. With that slicing, **no static particle action of the form M × (proper time) can make the geometry around it lose cells.** The relation deficit = 8πGM comes from the Hamiltonian constraint, and a fixed-T CDT sum does not impose that constraint. This is the same structure as Finding 2 of the GC122 design: with number = volume and proper-time slicing, clocks do not slow locally. What carries gravity there is the constraint and the "flow", not a local action.

So Stage 1b is redesigned as a test of that argument, and of what replaces it:
- **1b-i (no-go control).** A particle whose action depends on the geometry only through its worldline length. The forecast is no M-dependent deficit.
- **1b-ii (counted coupling).** A particle whose action counts the cells it occupies, which is the CVM counting rule. The forecast is a deficit that grows linearly in M. The scored question is whether its slope equals 8πG_eff, with G_eff calibrated separately from the volume-profile fluctuations. The analysis below predicts that it does *not*: the slope should be set by lattice entropy, not by G.

## The argument (paper)

1. **Fixed-length worldlines couple to nothing.** This is already in the Stage 1 plan. Every timelike edge has length a, so a worldline that steps one slice per edge has length T in every configuration. A weight e^(−M T) is a constant.
2. **Letting the path wander does not fix it for a heavy particle.** Take a propagator Σ_paths e^(−M·|path|) over edge paths that may also take spacelike steps. At large M it is dominated by the all-timelike winding paths, whose length is exactly T. Its dependence on the geometry is then only through ln(number of shortest paths), which is independent of M. The induced effect on the geometry saturates instead of growing with M.
3. **In the continuum, a static deficit costs no action.** For a static product geometry S¹ × Σ, ∫√g R = β ∫_Σ √h R₂ = 8πβ for any metric on the sphere Σ (Gauss–Bonnet). So the Einstein–Hilbert action does not care where the spatial curvature sits. A particle at rest at the tip of a cone has the same energy M for any deficit. In GR, δ = 8πGM is enforced by the Hamiltonian constraint, which comes from integrating over the lapse.
4. **CDT at fixed T does not integrate over the lapse.** Its sum is a proper-time propagator, Tr e^(−TĤ). Adding a particle of fixed energy shifts Ĥ by the constant M, which leaves the dominant state, and with it the geometry, unchanged.

**Consequence for the programme.** "Mass removes cells around itself" cannot come from a local matter weight in a proper-time-sliced ensemble. It needs either:
- the constraint, for example a sum over time extent T or a fixed total "energy" sector, or
- a matter weight that counts cells. That weight is exactly what Stage 2's counted PV vacuum would supply: a fermion determinant depends on the connectivity of the complex, not only on T.

## Set-up for the numerical test

- **Ensemble.** T = 64, N₃ = 16,000, k₀ = 4, ε = 0.002. A *marked worldline* is one vertex v_t per slice, with v_t linked to v_{t+1} by a timelike edge.
  - Geometry moves that would delete a worldline vertex ((6,2)) or a worldline edge ((3,2), or (4,4) on a worldline spatial edge) are rejected. This defines the ensemble symmetrically, because no move creates worldline elements.
  - A particle move picks a slice t and shifts v_t to a neighbour w in the same slice, provided w is linked to v_{t−1} and v_{t+1}. Metropolis acceptance uses symmetric proposals.
  - Exact detailed balance is gated as in C2, with the particle move included.
- **Couplings.**
  - (i) Length coupling: weight e^(−M·T), with the path all-timelike. The particle moves do not change the weight. This is the exact control: every observable must agree with M = 0.
  - (ii) Counted coupling: weight e^(−M Σ_t n(v_t)/n̄). Here n(v_t) is the number of tetrahedra in slab [t, t+1] that contain v_t, and n̄ is its ensemble mean at M = 0. This is the GC99/101 rule (lapse × proper cell volume) for a particle that occupies one vertex per slice.
- **M values.** M = 0, 0.05, 0.1, 0.2, 0.4 per slice, in units of the action, with two seeds each.
- **Deficit observables.**
  - Local: δ_t = 2π − q(v_t)·π/3, where q is the number of spatial triangles at v_t.
  - Coarse-grained: the spatial triangles within slice-graph distance r = 1, 2, 3 of v_t, compared with the same count at M = 0. This gives δ_r = 2π(1 − A_r(M)/A_r(0)).
  - Each is averaged over t and samples.
- **G_eff.** Fit the covariance of N₂(t) at M = 0 to the 2+1 minisuperspace effective action. Convert the fitted kinetic coefficient to 1/(8πG_eff), using V₃ = N₃ a³/(6√2) and A = N₂ (√3/4) a². The conversion is written out in `src/exgc122b_geff.py`, *before* the M > 0 runs.

## Frozen forecasts

| | Forecast |
|---|---|
| B0 | **Gate (control).** Coupling (i): every observable agrees with M = 0 within 2σ at all M |
| B1 | **Gate (linear response).** Coupling (ii): the slope d⟨δ₂⟩/dM at small M equals the fluctuation–dissipation value −Cov(δ₂, Σ_t n(v_t)/n̄) measured at M = 0, within 2σ |
| B2 | **Sign and growth.** Coupling (ii): ⟨δ₂⟩ increases with M (cells removed), and is within 2σ of linear for M ≤ 0.2 |
| B3 | **Not GR's G.** Coupling (ii): the slope dδ₂/dM differs from 8πG_eff by more than a factor of 2. *If B3 fails, the counted coupling reproduces δ = 8πGM, and the paper argument above is wrong in practice.* |
| C1 | Valid manifold throughout (gate) |

## Reading

- **B0 passes.** The fixed-length no-go is confirmed numerically. This was expected, but it checks the marked-worldline machinery.
- **B1 and B2 pass, B3 passes.** A counted matter weight does make mass remove cells, but the amount is set by lattice entropy, not by G. In a proper-time ensemble, mass sources geometry only through the constraint. Stage 2 then has to include the constraint, for example by summing over T or over the shift (the "flow" of Finding 2), and not only a matter determinant.
- **B3 fails (slope ≈ 8πG_eff).** The counted rule reproduces 2+1 GR's point-mass relation with one G. That would be strong support for "mass = missing cells", and Stage 2 can proceed as designed.

## Budget

- Code: marked-worldline constraints and the particle move in the numba engine, plus the C2 extension and the G_eff conversion. About one session.
- Runs, on the PI's PC: 5 M values × 2 couplings × 2 seeds at N₃ = 16,000, 10⁵ + 10⁵ sweeps. That is about 20 jobs × 0.6 core-h ≈ 12 core-h. Coupling (i) needs only M = 0 and 0.4, which brings it to about 8 core-h. Request a cap of 10.
- The in-run stop counts only busy jobs.

## What it cannot show

Nothing about Newtonian attraction, since there is none in 2+1, and nothing about the CVM's induced G. Stage 2's counted fermions are a different matter weight. The point of this test is whether a counted matter weight, in a proper-time ensemble, makes cells go missing by the GR amount.

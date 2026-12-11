# EX-GC137 design: a 4D random spinor substrate (EXPLORATORY)

Status: DESIGN ONLY, nothing run. Written 2026-12-11 after the PI closed EX-GC135 and EX-GC136 and asked to
"start designing the 4D construction". Each stage below needs its own go-ahead and cap.

## Why this is the next step

- GC135: on the regular (labelled) lattice the CVM tensor sector is right (TT speed 1.0007, G_rad 1.026), but the
  constraint sector has complex modes with growth about 0.18 c k at every k up to mu. A labelled lattice is
  therefore only a continuum approximation, not the discrete physics.
- GC133 (scalar/Hodge sea) and the desk argument: on a random intrinsic substrate (points scattered in proper
  volume, links from Delaunay in the metric) relabelling invariance is exact sample by sample, so rho_g = 0 and the
  mean O(p^2) kernel is forced to be linearised Einstein-Hilbert (Fierz-Pauli uniqueness).
- GC136 (2D prototype): spinors on random points work. Voronoi weights + Levi-Civita spin transport + an intrinsic
  Wilson term give the exact sphere Dirac spectrum (0.021% at N 16000), and with PV partners the random torus gives
  the universal shape response ln|theta3/eta|^2 (0.2746 +- 0.018 vs 0.2740), where a labelled grid is off by
  24-42x with an extensive, graviton-mass-like term. PV cancels the re-linking noise about 10x.

The 4D build carries GC136 into the dimension the CVM paper is about, and is the only route we have to a test of
the GC135 growing modes on a substrate that has no labels.

## Construction (vertex spinors, recommended)

1. **Substrate.** Poisson points with unit density in proper volume on a 4-torus of side L (flat first; curved
   later by sampling in sqrt(g) d^4x). Periodic Delaunay from `exgc133e` (margin copies, general d). Each
   realisation is relabelled at random; nothing depends on the labels.
2. **Geometry from the triangulation only.** For each edge ij of length l_ij, the dual (Voronoi) facet weight
   |*e_ij| = l_ij * sum over 4-simplices T containing ij of ( -|T| grad(lambda_i) . grad(lambda_j) ),
   which is the P1 finite-element stiffness (the 4D version of GC136's l(cot a + cot b)/2). Vertex volume
   V_i = sum_j l_ij |*e_ij| / (2d), d = 4. Unit normal n_ij = (x_j - x_i)/l_ij in the local frame.
3. **Frames and transport.** A tetrad at each vertex (flat: global frame, or random rotations for the gauge test;
   curved: symmetric vierbein of g at the vertex). Spin transporter U_ij in Spin(4) = SU(2) x SU(2) from the
   rotation that carries frame j to frame i along the edge (Levi-Civita for the piecewise-flat geometry). On the
   torus use vertex lifts (GC136 lesson: edge principal lifts can flip the spin structure); antiperiodic (AP)
   boundary conditions in all four directions, implemented as edge signs.
4. **Operator.** 4-component Euclidean spinor per vertex, Hermitian gamma matrices.
   D psi_i = (1/V_i) sum_j (|*e_ij|/2) [ (gamma.n_ij) U_ij psi_j + r (psi_i - U_ij psi_j) ] + m psi_i,
   with r = 1. The first term is the GC136 hop; the second is the intrinsic Wilson term (no lattice axes, so it is
   relabelling invariant). Without it the naive operator has doublers (GC136: 40 of 40 low levels).
5. **Vacuum.** Design A flavours: m = mu, 2mu, 3mu physical plus PV 4mu, 5mu, 6mu with weights fixed by
   STr M^0 = M^2 = M^4 = 0 (same as GC135). For the Stage A shape test the 2D-style triple
   (m 0, 0.6, 0.9; c 1, -1.8, 0.8 scaled to 4D, fixed before any run) is the cheaper alternative; the choice is made
   in the Stage A plan, before data.
6. **Observables.** ln det (D^dag D)/2 per flavour, combined with PV weights; its response to a metric change of
   the points (strain, then long-wave curvature).

### Alternative (kept on file, not recommended first)

Spinors on 4-simplices with transporters across shared tetrahedral faces (the dual-cell version). Closer to a
Regge/Dirac-Kahler picture, but there are about 31x more 4-simplices than points in Poisson-Delaunay 4D, so cost is
roughly 31^3 for dense algebra. Only worth it if the vertex version fails a gate it should pass.

## Exact benchmark already computed (desk)

For a flat 4-torus with AP spinors, the universal (substrate-free) part of the PV-regulated ln det has an
image-sum form
  ln det D = -2 V Gamma(2)/pi^2 * sum_{w != 0} chi(w) / |B w|^4 ,   chi(w) = (-1)^(w1+w2+w3+w4),
with B the torus basis. Checked in 2D (where the same method gives 0.2739533 vs the theta/eta value 0.2739527).
For the volume-preserving strain diag(e^eps, e^-eps, 1, 1) the 4D shape response
  Delta(eps) = ln det(eps) - ln det(0) is
  **Delta(0.15) = 0.136153, Delta(0.3) = 0.596180** (image sums converged at R 12-16).
Like the 2D test, this number is the same for any regular-enough substrate in the continuum limit; a labelled
lattice adds an extensive term proportional to L^4 (the graviton-mass-like term), a random substrate should not.

## Stages

| Stage | What | Size | Cost estimate | Gate / forecast |
|---|---|---|---|---|
| A | Engine + flat checks: free spectrum vs continuum, doubler count with r=0/1, random-frame gauge invariance (exact), relabelling invariance (exact), AP sign check. Then the strain test: Delta(0.15), Delta(0.3) on random vs labelled Kuhn lattice | L 4-6 (N 256-1296, dim 1-5k dense) | ~1-2 core-h cloud | gauge/relabel to 1e-10; random torus Delta within its seed error of 0.136/0.596; labelled lattice off and growing with L^4 |
| B | Long-wave curved response: points Poisson in sqrt(g), vertex vierbeins, spin connection on edges. Measure the induced stiffnesses (TT K_T, lapse K_N) and the one-G ratio 1/4 | L 8-16 (N 4k-65k) | 10-40 core-h; needs stochastic traces + sparse iterative solves (dense log-det infeasible) | K_T > 0, K_T/K_N = 1/4 within error; no graviton-mass term |
| C | Dynamics on the random substrate: the GC135 real-time kernel rebuilt as an ensemble mean; check that the growing constraint modes are gone (rho_g = 0) | as B | not costed until B passes | no complex roots in the scalar/vector sector |
| Later | Lorentzian / causal-set real-time version (PI open to it) | - | - | - |

Stage A is the only one proposed now. Its formal plan (frozen forecasts, seeds, tolerances, in-run stop) is written
and committed after the PI picks it, before any production run. Engine development will reuse `exgc133e`
(periodic Delaunay, P1 weights) and `exgc136` (transport, Z2/vertex lifts, PV log-dets).

## Risks we know about

- Poisson-Delaunay in 4D has slivers (near-flat 4-simplices) that make some |*e_ij| negative. In 2D negative
  cot-weights were rare and harmless; in 4D they are more common. Plan: report the fraction, test both the raw
  weights and a Laplace-Beltrami-safe variant (intrinsic Delaunay flip is not available in 4D, so the fallback is
  a short Lloyd relaxation of the points, declared before data).
- Re-linking noise grew with L in GC136 (L32 seed error 1.6 SE low). In 4D the noise per sample is larger; PV
  cancellation is essential and many seeds will be needed. Stage A sizes its seed count from a dev pilot.
- The Wilson term on random links may leave low-lying near-zero modes on bad realisations; GC136 saw none on the
  sphere at N >= 1000, but this is checked in Stage A before any shape number is scored.
- Stage B cost depends on stochastic log-det estimators (Hutchinson + Lanczos or rational approximations); their
  variance has to be measured before a budget can be given.

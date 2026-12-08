# Locally causal triangulations for the constraint route: go/no-go (reading only)

2026-12-08 | EXPLORATORY, literature reading, no compute | Claude | Richard: "ok, do that" (15:27 UTC), after asking whether a CDT-style model with variable clock rates would be worth the effort and whether a GR-like result would be new physics. CVM, our construction. Follows `spec/EX-GC122_constraint_design.md` and the EX-GC122 Stage 2 note.

## Recommendation: no-go for now

Do not build a locally causal engine now. Return to the CVM paper line. Revisit only if a cheaper argument shows that the extra clock freedom is actually used by the dynamics.

Four reasons:

1. **The extra clock freedom is barely used.** Jordan and Loll's locally causal model drops the global time slices. But its simulations stay almost perfectly foliated: only about 17 of about 40,000 tetrahedra are of the new, non-foliated types at α ≈ −1/2. The papers do not give that share at α = −1, where most of their results are. If the dynamics hardly uses the local-lapse freedom, a mass has nothing new to work with, and we would most likely see Stage 2's entropic dent again.
2. **In 2+1 dimensions a static point mass does not slow clocks.** In 2+1 GR, the space outside a point mass is a flat cone with a missing wedge (the deficit 8πGM), and clocks run at the same rate everywhere. The local lapse is needed only as the variable that imposes the constraint. The observable is still the deficit, not a redshift. My proposal of 2026-12-08 listed "does its clock tick fewer times" as a test. That was wrong for 2+1, and I withdraw it.
3. **The engine is a large and uncertain build.**
   - It needs four tetrahedron types instead of two, Pachner moves in several "flavours", and new bubble, pinching, polar and collapse moves.
   - It needs a light-cone check at every link, with no proof that this guarantees light cones at vertices.
   - The move set is not proven ergodic, closed time loops were never tested for, and parts of the phase diagram thermalise poorly.
   - The details are in Jordan's thesis, which is not on arXiv.
   - Realistically this is many sessions before any physics, and it is still 2+1, with no Newtonian force.
4. **The induced-gravity part is where our claim lives, and Stage 2 has already weakened it.** Stage 2 found the counted vacuum's effect on this geometry small (+0.006 by reweighting against +0.031 forecast), and the two ways of computing it disagreed. Free clocks do not address that.

## What the literature shows

**Locally causal (non-foliated) CDT.**
- Jordan & Loll, arXiv:1305.4582 (PLB 724, 2013) and arXiv:1307.5469 (PRD 88, 044055, 2013), 2+1 D.
  - Spacelike and timelike links; 11 possible tetrahedron types, of which 4 are used (standard CDT uses 2).
  - Causality is imposed per link (exactly one pair of light cones around each spacelike link) and checked per vertex.
  - Regge action with a gravitational and a cosmological coupling.
  - "Time" is defined without slices, as the average path length to the future pole minus that to the past pole. The authors state this has no claimed local physical meaning.
- **Results.**
  - A de Sitter universe emerges, as in CDT, with dimension 2.85–3.0 from finite-size scaling at N₃ = 40k–160k.
  - Equivalence with foliated CDT is conjectured, not proven.
  - No matter, point mass, clock rate, lapse or Hamiltonian constraint appears in either paper.
- **Follow-ups.**
  - Loll and Ruijl did a 2D version, arXiv:1507.04566.
  - Loll's 2019 review (arXiv:1905.08669) says a 4D non-foliated analysis is neither in reach nor a priority.
  - Earlier lapse-label work in 1+1 and 2+1 (Markopoulou & Smolin; Konopka, hep-th/0505004) found that relaxing the foliation reproduces CDT only with ad hoc limits on foliation-breaking simplices.

**Mass and gravity in CDT.**
- Khavkine, Loll, Reska, arXiv:1002.4618 (CQG 27, 2010).
  - A point mass is a worldline with action M × length, in 4D Euclidean CDT.
  - They derive the volume profile it should produce (Schwarzschild–de Sitter) but ran no simulations.
- Ambjørn et al., arXiv:1504.01065 (2015): particle worldlines are used only as Wilson-loop observables.
- **No CDT paper was found that measures a mass's gravitational field, the Newtonian limit, a deficit angle or time dilation.** The 2019 review says matter coupling in 4D CDT is little researched.
- The closest is Euclidean (not causal) dynamical triangulations: Dai, Laiho et al., arXiv:2102.04492 (2021), Newtonian binding of two scalar particles in 4D.

**Induced (Sakharov) gravity on dynamical lattices.**
- Shamir, hep-th/9402109 (1994): an argument that a random lattice with matter and no gravity action induces gravity. No numerics.
- Bilke et al., hep-lat/9804011 (1998): matter fields change the 4D simplicial phase structure. They did not test induced G.
- Raasakka, arXiv:2505.07102 (2025): induced gravity from a free scalar on 2D Lorentzian triangulations, analytic.
- **No Monte Carlo study was found that removes the Einstein term and checks that matter alone supplies G, or that a mass's dent follows that G.**

## Is it new physics?

- **With the Einstein term on:** a GR-like dent from a mass would confirm that CDT (or its locally causal form) does what it was built for. It would be a real gap-filler for CDT, since nobody has measured a mass's field there, but it would not be ours and it would not be new physics.
- **With the Einstein term off and G from the counted vacuum:** this is unclaimed ground and it is the CVM thesis (Sakharov on a causal lattice, done exactly). It would be a new mechanism for known gravity.
- **New physics:** it would become new physics only if the counted version predicted something GR does not, such as G fixed by counting matter species, or a G–Λ relation. Nothing in hand points to one yet.

## What would change the answer

- **A cheap check that the lapse freedom is used.** For example, in a 1+1 or small 2+1 toy, measure whether a heavy worldline increases the share of non-foliated cells near itself. If it does strongly, the engine becomes worth building.
- **A Stage-2-type result showing a large, reliable vacuum effect on the geometry.** That could come at a different N_f or size, with the sampler disagreement (B5) resolved. Until then, the induced-G question has no positive signal to carry forward.

## Sources

arXiv:1305.4582, 1307.5469, 1507.04566, 1905.08669, 1002.4618, 1504.01065, 2102.04492, hep-th/0505004, hep-th/9402109, hep-lat/9804011, 2505.07102.
- **Read in full or in large part:** 1305.4582, 1307.5469 (the last third from a summary), 1002.4618 (the second half from a summary), and the relevant parts of 1905.08669.
- **Abstracts only:** the rest.
- **Not read:** Jordan's thesis.

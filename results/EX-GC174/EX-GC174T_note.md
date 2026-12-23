# EX-GC174T — Internal topological transport: obstruction and intrinsic matching

2026-12-23 · EXPLORATORY · ChatGPT/Codex · Desk investigation complete; PI closure pending.
[Plan](../../spec/EX-GC174T_plan.md) (frozen pre-run at 20b1688), [source](../../src/exgc174t.py), [data](EX-GC174T_desk.json).
**Finding:** The natural shared-face transport generates the full S5 permutation group on two tiny flat Delaunay complexes, leaving zero globally covariantly constant sum-zero directions. A parameter-free candidate based on minimum convex mismatch of intrinsic facet fractions restores exactly four such directions, but is a new proposed transport law, not derived physical dynamics. It identifies size ranks, not individual shared vertices. No full vacuum or gravity test.

## A. What the previous work already establishes

See GC174B/C, GC170 T2/T4, GC128, GC141, GC162, GC171 and the prior-art search in the plan. In particular the odd-hinge result is already analytic in B; this extension investigates the *combined* holonomy of all loops and a new transport alternative. This is not a rerun of previous Poisson uniform-shear or torsion tests.

Let q be the five internal child-volume fraction deviations times ell with sum q=0. There are four local coordinates. A shared-face link maps four shared vertices and the remaining vertex to its counterpart. On a closed triangular hinge with n incident 4-simplices, its loop permutation fixes the three hinge vertices and swaps the other two exactly when n is odd. The transposition has eigenvalues (1,1,1,-1) on the four-dimensional sum-zero subspace. A local relabeling conjugates the loop matrix, so cannot change these eigenvalues. Multiplying by scalar signs on four-dimensional links also cannot remove determinant -1. This flux occurs around a contractible loop of a flat complex: internal connection curvature, **not** proof of nontrivial global spacetime topology, a spinor, a ghost or a negative-energy mode.

A positive nearest-neighbor norm of transported differences on one odd cycle reduces to three periodic branches and one antiperiodic branch. Its dimensionless operator has eigenvalues 4 sin²(pi j/n) (three copies) and 4 sin²(pi(j+1/2)/n) (one copy). Exactly three zero modes; the twisted minimum is 4 sin²(pi/(2n)), which falls with n. Numerical n=3,5,7,9,11,13 spectra match to 7.11e-15 absolute. This is a loop eigenvalue in a unit-weight graph, **not a physical particle mass**.

On a connected finite graph, fix a root and transport along a spanning tree. A covariantly constant q must be fixed by every fundamental loop product. The full group is obtained by closing those permutations under multiplication; an invariant five-vector is constant on each orbit, so the sum-zero dimension is number of orbits minus one.

## B. A geometric candidate: match facet ranks

Take each parent simplex's five opposite facet proper 3-volumes A_i, define f_i=A_i/sum A. These are intrinsic shape descriptors (not the fluctuating internal child fractions q). Propose that an intercell bijection P minimizes the GC174 dimensionless convex mismatch

    C(P) = sum_i [ (f_i - f'_P(i))²/2 + (f_i - f'_P(i))⁴/8 ].

For a<b and c<d, strict convexity of h(x)=x²/2+x⁴/8 implies h(a-d)+h(b-c) > h(a-c)+h(b-d): integrate the positive h'' over the rectangle [a,b]×[c,d]. Removing any inverted assignment lowers C, so the unique optimizer when both sets of ranks are distinct is same-rank matching. No adjustable coefficient or ambient axis is used. Relabeling either simplex just relabels its assignment. This rule is rotation invariant in the flat Euclidean control.

Let R_s be the local-to-rank permutation. Then P_{s→t}=R_t^{-1} R_s. Every loop product telescopes to identity; the four independent uniform rank-coordinate modes exist on any connected complex with distinct f. Positive isotropic link norm and symmetric GC174 quartic mismatch on the q differences are exactly equivalent to those in rank coordinates. This does not give four independent quartic scalar potentials: q remains five components constrained to zero sum. It is an exact kinematic basis equivalence for this particular scalar action, not a physical explanation of why real elements should swap identity.

## C. Tiny geometry controls (not a simulation of gravity)

Two seeded iid point sets in a unit 4-cube, independently restarting seed 17420261223; ordinary SciPy 4D Delaunay, nonperiodic boundary; hinge statistics exclude open/noncycle links. Shared-face and rank transports on identical graphs. Unit graph weights, not a physical continuum operator. Exhaustive all-120 assignment checks per edge, all fundamental loops and closed hinge cycles, rotation and independent relabel controls, fixed-connectivity shears. No parameter fit. Results:

| Quantity | 48 points | 96 points |
|---|---:|---:|
| 4-simplices / links | 535 / 1265 | 1548 / 3732 |
| Closed hinges (odd) | 987 (517; 52.38%) | 2953 (1562; 52.90%) |
| Open/noncycle hinges excluded | 290 | 552 |
| Fundamental loops | 731 | 2185 |
| Shared-face nonidentity loops | 624 | 1863 |
| Shared-face holonomy group order | 120 (S5) | 120 (S5) |
| Exact covariantly constant sum-zero modes | 0 | 0 |
| Rank nonidentity loops | 0 | 0 |
| Rank holonomy group order | 1 | 1 |
| Rank exact covariantly constant sum-zero modes | 4 | 4 |
| Shared/rank mismatch cost ratio | 2.996 | 3.094 |
| Mean shared vertices preserved out of four by rank match | 1.458 | 1.399 |
| Minimum adjacent facet fraction gap | 3.62e-5 | 1.41e-5 |
| Minimum second-best assignment cost gap | 3.64e-7 | 1.36e-8 |
| Links changing assignment, eps=0.001 | 0/1265 | 5/3732 |
| Links changing assignment, eps=0.01 | 35/1265 | 103/3732 |

No parity or rank-loop failures. No numerical ties below 1e-12 on these samples. No rank minimizer discrepancies; rotation/relabel descriptor errors below 1e-15, zero equivariance failures, quadratic and quartic q edge costs agree below 7e-18. All implemented identity controls pass. S5 is observed on both finite samples, not an analytic proof for arbitrary Poisson realizations. Absence of exactly covariantly constant vectors here is not proof of a thermodynamic mass gap. The odd-loop fraction is compatible with the earlier GC170 record but is not new evidence of a gravitational effect.

## D. Other transport route: actual displacements

An orthonormal sum-zero basis Q (5×4) gives J_s=X_s^T Q from simplex vertex coordinate matrix X_s. Relative q displacements map to ambient displacement up to the common length scale. J_t^{-1}J_s transports identical displacements, hence telescopes around all loops. It is not generally isometric in the original fraction norm: median norm defect ||T^T T-I||_F/2 (normalized Frobenius) about 1.98 and 2.02; slivers worsen conditioning. With the Euclidean pullback metric J_s^T J_s it is isometric (relative error <=5.21e-13). Polar decomposition J_s=O_s H_s permits orthogonal O_t^T O_s preserving the fraction norm and trivial loops (max errors 4.22e-15 for polar loop controls, 2.95e-13 for affine). Rigid-frame and relabel covariance controls pass. This is a genuine displacement/tangent identification, not the four independent internal scalar branches required by GC174C. Curved extension would require a physical connection and Lorentzian kinetic analysis; cannot substitute a vector/Hodge heat kernel without derivation.

## E. Interpretation and the unresolved mechanism

The facet rule uses geometry rather than vertex labels, with no mass or transport fitting. But the minimum-mismatch *selection principle* has been added, and the use of parent-facet area fractions in the GC174 potential is a hypothesis, not a count-derived interaction. The minimizer typically does **not** preserve individual shared vertices. A regular simplex has five equal facet weights (numerical range 5.55e-17); stretches by +/-1e-7 yield different orderings. Rank swaps are discrete while geometry moves continuously. The isolated symmetric q action is related by a permutation of coordinates, so those swaps alone need not change its determinant; for physical ancestry, time evolution and couplings to spinors they may matter. The nonzero cost of the proposed facet matching is merely a selection objective in this test. If interpreted as an actual energy, its dependence on the geometry must be included in the vacuum variation, including uniform-shear and volume responses. One cannot minimize with an energy then omit its stress. No evidence yet that the rule emerges from local proper event counts, nor that it protects the desired sign of 1/G.

**Decision:** Shared-face identity transport cannot supply four exact uniform scalar modes on these controls; do not use it as four globally trivial modes. Rank matching is a conditional scalar-sector construction that resolves this particular algebraic obstruction, not a completed physical vacuum. Retain actual shared-face transport as a separately defined possible frustrated internal sector (its positive spectrum and infrared behavior would have to be studied independently). Before GC174D/E or a breather run: (1) decide whether matching can arise from a conservative microscopic interaction, including background energy, tie crossings and proper-time evolution or a symmetry eliminating its stress; (2) if so, derive the shared external–internal strain with the same event weights on that graph and check scalar/spinor compatibility. If not, abandon the rank route instead of tuning the matching or subtracting its shape cost by hand. Keep the historical GC174B/C status and finite-grain gravity gaps unchanged.

Compute: one process, numerical libraries limited to one thread, successful run process CPU 0.875 s (0.000243 core-h); first attempt reached JSON output but NumPy orbit integer serialization failed; converted those integer values to native Python ints and reran without altering the equations or criteria. Total comfortably below 0.02 core-h; no background production solver. Python 3.13.2, NumPy 2.2.4, SciPy 1.16.1. Reproduce from repository root: `python src/exgc174t.py results/EX-GC174/EX-GC174T_desk.json`. See data for all controls. These are exploratory results, not PI closure.

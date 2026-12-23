# EX-GC174B — Four internal simplex-volume modes: local count passes, trivial transport fails

2026-12-23 · EXPLORATORY · ChatGPT/Codex · CVM, our construction. PI closure pending.
[Plan](../../spec/EX-GC174BC_plan.md) committed before checks at 0aab0d04ca0a03b9e794c1debca57dd62d7ed686; user authorized B/C.
[GC174](EX-GC174_note.md) · [prior review](../../review/EX-GC174_claude_review.md) · [C](EX-GC174C_note.md).
No new triangulation/production run. Same single-process desk check as C on PI Windows PC; combined timed CPU 0.0625 s, Python 3.13.2, NumPy 2.2.4, SciPy 1.16.1, one numerical thread. A first script attempt stopped on a Python local variable shadowing the shift function; renamed variable, no change in test or criteria.

## Conclusion

**An interior subdivision of an existing 4-simplex supplies four independent, frame-invariant local geometrical coordinates from five fractional proper volumes with a fixed sum. But the natural shared-face transport is not the identity around odd-valence hinges: one of the four modes acquires a minus sign even in flat spacetime.** Applying the derived parity rule to the existing GC170 interior-hinge histogram predicts such a sign in 22,890 of 43,761 loops (52.3%). This is a serious obstruction to using four globally independent, untwisted scalar copies for the GC174 vacuum cancellation. The local count is kinematic and conditional on positive internal inertia, not a proof of four physical Lorentzian DOFs. Retain this as a geometrical candidate with a nontrivial internal connection; reject the trivial-transport reading. No gravity sign, vacuum cancellation or localized particle has been demonstrated.

## 1. What geometry supplies four coordinates?

Take a nondegenerate proper Euclidean 4-simplex with five vertices x_i (i=0,...,4). Put one candidate interior subelement y inside. Join y to each opposite facet. Denote the five child proper 4-volumes V_i, and V the parent simplex volume. In a flat simplex with piecewise affine geometry,

$$
v_i=V_i/V,\quad v_i>0,\quad \sum_i v_i=1,\quad y=\sum_i v_i x_i.
$$

The ratio follows directly by determinant multilinearity with one parent vertex replaced by y; it is the corresponding barycentric coordinate. The five child volumes exactly partition the cell, irrespective of its aspect ratio. For an affine transformation x→Ax+b of the entire geometry, each volume is multiplied by |det A| and the ratios are unchanged. This includes rigid rotation, translation and also simultaneous affine deformation. Relative motion of y within the parent changes the fractions.

For fixed parent vertices, the map y→v has a 5×4 Jacobian of rank 4: the inverse affine coordinate map of a nondegenerate simplex. The sum constraint leaves exactly four local independent coordinates without choosing one per spacetime axis, and without adding a fourth copy because of a desired count. Define

$$
q_i=\ell(v_i-1/5),\quad \sum_i q_i=0.
$$

Here ell is a supplied proper scale, so the GC174 length-pair potential can be applied to these length-valued coordinates. It is a new *conditional* use of that potential: fractional volumes are not themselves literal link lengths. The existence of an interior element, common reference scale, positive proper-time internal inertia I and equal weighting of the five components are additional assumptions. If y is simply an ordinary spacetime mesh vertex, its position variation may be partly gauge or constrained in Lorentzian dynamics. We have not derived a canonical Hilbert space or a positive four-mode Lorentzian kinetic term from that embedding. If the volumes are integer event counts, a continuous harmonic treatment further requires a regime in which the fractions may fluctuate; this is not yet shown. Treat this as an internal substructure candidate, not dynamical metric/graviton modes.

For a supplied n-site internal ring, with the same parent vertex ancestry at every ring site, use the GC174 mismatch U on the five differences q_{i,j+1}-q_{i,j}, with a common positive kinetic coefficient. Let Q be a 5×4 orthonormal basis for the sum-zero space, q=Qz. Then the harmonic action is proportional to

$$
I\sum_j|\dot z_j|^2/2-\kappa\sum_j |z_{j+1}-z_j|^2/2 .
$$

It has four identical periodic ring branches with m_j²=4(kappa/I) sin²(pi j/n); four free internal uniform modes, which must be counted. The quartic term is the sum of the fifth-coordinate fourth powers restricted to Qz; it is not four freely chosen nonlinear oscillator copies. The putative equal boson/Fermi hop t is still not derived. No kinetic norm or constraint reduction beyond the sum constraint is implied by the volume count.

## 2. How the modes transform

A rigid rotation of the external geometrical frame changes none of the v_i, so these are not the components of a spacetime Hodge one-form. Changing vertex labels permutes them. On the four-dimensional sum-zero space the induced representation is the standard representation of the permutation group S5. It is orthogonal, and independent of external orthonormal-frame choice. This addresses the distinction made in Claude's review locally, but is not sufficient for four global minimal scalars.

A seemingly intrinsic transport across neighboring 4-simplices A and B that share four vertices is to keep those four vertex identities and map the one removed vertex to the one new vertex. It is the unique bijection that fixes all common vertices; it preserves the five-component Euclidean norm, the sum constraint and the symmetric mismatch. Independent relabelings are gauge choices, conjugating the transport product on a loop.

Consider the dual loop around an interior triangular hinge H={h0,h1,h2}. In a simplicial manifold its link is a cycle; incident 4-simplices have vertex sets

$$
s_i=H\cup\{u_i,u_{i+1}\},\quad u_{n}=u_0.
$$

Each step fixes H and one link vertex, replacing the other. Tracking the two non-hinge identities through the whole cycle returns them unchanged for even n, swapped for odd n. For the induced four-mode holonomy:

| n parity | Equiv. eigenvalues on sum-zero space | determinant |
|---|---|---|
| even | +1,+1,+1,+1 | +1 |
| odd | -1,+1,+1,+1 | -1 |

The negative eigenvector is the relative difference of the two non-hinge fractions; it is in the physical candidate sum-zero tangent space, not the discarded common mode. This is a permutation holonomy; it is not automatically a spacetime spin connection. In particular an odd cycle has this obstruction regardless of its physical deficit angle. External-cell transport and the GC171 **internal** ring phase are distinct; an odd external loop is not an automatic internal mass twist.

### Reuse the archived GC170 hinge data

The fresh calculation is a parity classification of the old histogram, **not** a re-run or new Delaunay sample. GC170 T2 counted 43,761 interior triangular hinges in a 20,000-point flat 4D Poisson-Delaunay model with maximum absolute measured flat deficit 1.97e-13 rad. Using its archived valence histogram, the odd counts are 7,819+10,600+3,825+599+47=22,890, i.e. 52.3068%; even 20,871. Conditional on the shared-face bijection and manifold hinge links, these would carry the one negative eigenvalue. This does not mean 52.3% of scalar modes throughout the bulk are negative norm, nor is it a measured lattice vacuum response. It is a count of hinges with a predicted transport sign despite essentially zero geometric curvature.

## 3. Why simply making labels disappear does not solve it

Suppose we quotient the five fractions by unrestricted permutations and want smooth scalar coordinates at the symmetric vacuum v_i=1/5. The gradient of any differentiable symmetric function there must be invariant under all permutations, hence proportional to (1,1,1,1,1). Its differential vanishes on the sum-zero tangent space. Thus four smooth permutation-invariant coordinates cannot provide four linear oscillator directions there. E.g. the map (sum v_i², sum v_i³, sum v_i⁴, sum v_i⁵) has rank zero there, although at distinct fractions its Jacobian restricted to the sum-zero tangent has rank four (Vandermonde determinant). Sorting fractions is not smooth at coincidences. Choosing a permanently asymmetric geometry or persistent internal labels might give physical labels, but needs an actual vacuum selection and transport law. We cannot simply choose nondegenerate fractions to cure the issue.

The nontrivial-bundle interpretation is not ruled out: the modes can still be scalar under external rotations while carrying internal permutation transport. Its covariant gradient would contain the corresponding link matrices. But its high-frequency spectrum, uniform response and effective curvature contribution must be calculated for that bundle. It is not four copies of the ordinary untwisted scalar Laplacian used in GC174. No claim that the curvature coefficient is necessarily the Hodge-vector coefficient either.

## 4. Algebra checks

Run from repo root:
python src/exgc174bc.py results/EX-GC174/EX-GC174BC_desk.json

| Check | Result |
|---|---:|
| Local rank, nondegenerate test simplex | 4 |
| Determinant-ratio finite-difference Jacobian vs inverse affine | 4.05e-12 max error |
| Rotation/affine and vertex relabel consistency | 2.50e-16 / 1.67e-16 |
| Projected eight-site ring Hessian | 32 modes, 4 zeros, lowest -1.22e-15 (roundoff) |
| Smooth invariant-map rank symmetric / distinct | 0 / 4 |
| Generic invariant-map finite difference | 9.31e-12 |
| Explicit loops n=3–14, parity prediction max eig error | 4.44e-16 |
| Independent random relabels, holonomy eigenvalue error | 4.44e-16 |

All desk identities pass; physical transport prerequisite does not pass. Same-author check, no independent replication. Records in EX-GC174BC_desk.json.

## Decision

Retain the volume partition as a nontrivial candidate for four intrinsic local coordinates. Do not count them as four global free physical scalars yet. The natural unlabeled shared-face transport is obstructed on the archived flat geometry. A next construction must supply either (i) a physical frame-independent internal ancestry with a derived transport (not externally assigned labels), or (ii) a consistent dynamical internal permutation connection and show the actual spectrum and curvature response, including the possible zero-mode force. A real Lorentzian constrained kinetic law remains necessary. C proceeds only as a conditional flat operator identity independently of this unresolved transport, not a combined solution. No production authorized.
# EX-GC213 — Which random geometric transports support the GC212 symmetry?

2026-12-27 · Codex · EXPLORATORY · [Frozen plan](../../spec/EX-GC213_plan.md) at 93255db · [Results](results.json) · [Independent checks](recompute.json)

**The original four-dimensional cell geometry did not supply the GC212 symmetry in the representations tested.** A six-component area variable failed on every 4-sphere sample. Geometry did supply the required operation on oriented two-dimensional tangent planes. In four dimensions an eight-component construction passed, at the price of two equivalent sets of modes with identical dynamics. A local energy difference between them preserved geometric covariance and destroyed the pairing.

The distinction is physical. A network can carry a rule for exchanging two kinds of disturbance without requiring that they cost the same energy. We found such an exchange rule. We did not derive a circulating vacuum state.

## What was tested

[GC212](../EX-GC212/EX-GC212_note.md) put a six-position ring with π flux at each vertex. Here we removed both inputs. Imagine taking a candidate internal operation around a closed path. An individual arrow may come back rotated. The question is whether applying the operation before or after that rotation always gives the same answer.

For a real symmetric Hamiltonian, seek a real orthogonal operation B at every site that squares to −I. Such an operation is skew-symmetric. Its product with complex conjugation is an antiunitary symmetry squaring to −I, which forces equal-energy pairs. For a link U carrying j to i and local energy matrix D the requirements are

$$
B_i U_{ij}=U_{ij}B_j,\qquad [B_i,D_i]=0,\qquad B_i^2=-I.
$$

For orthogonal links, transport a root matrix along a spanning tree. All remaining loop rotations must commute with that root matrix. We solved the linear equations for all skew matrices, then explicitly checked the square and link equations for the positive cases. Zero solutions exclude the proposed local operation. A one-dimensional solution space with a verified square selects it up to sign. Six directions allow many choices. The space dimension counts operators, not particles.

## A. Returning to GC174T–W

[GC174T](../EX-GC174/EX-GC174T_note.md) asked whether individual vectors survive transport. We reused its two flat 4D samples, basis and matching rules to ask whether an operation survives. The samples contained 535 and 1,548 simplices from 48 and 96 points.

| Transport on four child-volume modes | Parallel skew directions on each sample | Interpretation |
|---|---:|---|
| Identify vertices across shared faces | 0 | The earlier full permutation group leaves no compatible B. |
| Match by facet-size rank | 6 | Trivial loop transport permits a B but does not select one. |
| Same rank matching with four distinct local energies | 0 | A diagonal splitting in rank coordinates removes the freedom. |
| Literal child contact from GC174W | Excluded by rank | All 4,997 contacts have rank one. |

A rank-one contact has a one-dimensional image. Compatibility would make that real line invariant under B, impossible for an operator squaring to −I. This local argument needs no assumptions about the other links. It applies when that contact is the full block between two cells.

[GC174U](../EX-GC174/EX-GC174U_note.md) found a preference for trivial transport in a positive harmonic model. That preference alone would leave the choice of B open. [GC174V](../EX-GC174/EX-GC174V_note.md) identified separate spinor compatibility constraints. [GC174W](../EX-GC174/EX-GC174W_note.md) also found that the Wilson model could favor defects. None of those difficulties is removed by the rank-matching control.

## B–D. Can curved geometry supply its own operation?

We sampled 24 random networks on each of the unit 2-sphere and 4-sphere, eight each at 16, 32 and 64 vertices. The convex-hull edges specify neighbors. Vectors travel by shortest-geodesic parallel transport as in [GC207](../EX-GC207/EX-GC207_note.md). The spectral diagnostic uses a unit-weight connection Laplacian and the same scalar potential on all components at a vertex. It is not a rerun of the GC207 photon action.

| Geometry and variables | Skew directions on every sample | Samples with all levels paired | Largest adjacent-pair splitting per sample |
|---|---:|---:|---:|
| 2D tangent vector | 1 | 24/24 | ≤ 3.2 × 10⁻¹⁴ |
| 4D tangent vector | 0 | 0/24 | 1.93–4.37 |
| 4D oriented area, six components | 0 | 0/24 | 0.156–0.346 |
| 4D one-forms plus three-forms, eight components | 1 | 24/24 | ≤ 1.4 × 10⁻¹³ |
| Same eight components, extra 0.03 on three-forms | 0 | 0/24 | 0.030 to numerical precision |

The table pairs consecutive levels in ascending order. A failure means the whole spectrum is not paired. It does not exclude individual crossings. All frozen forecasts A–D passed. The nullities were unchanged at all three singular-value thresholds. On the 4D area samples even the smallest singular value was above 9.69 in the unnormalized loop test.

### Why the dimension matters

On an oriented surface, turning a tangent arrow by 90 degrees commutes with parallel transport. Two turns reverse the arrow. This is the algebra of GC212’s half-turn on a twisted ring, obtained here without a ring.

In oriented Euclidean four-space the Hodge star maps a directed area to its perpendicular area. Applying it twice returns the original area with a **plus** sign. The full skew search ruled out alternatives in this six-component transport on the samples. Matching the number of GC212 components did not match the symmetry.

There is a constructive alternative. A one-form has four components. Its Hodge dual is a three-form with four components. The star interchanges the two and squares to **minus** identity. It commutes with orientation-preserving metric transport. In dual coordinates this is simply two copies of vector transport with B exchanging them and supplying a minus sign on the return.

That last observation is also the limitation. Equal copies guarantee an exact doublet. The metric by itself allows a separate scalar energy for each degree of form. The 0.03 control tests that freedom. Even a protected doublet would need an independently defined current and physical dynamics to establish circulation. [GC211](../EX-GC211/EX-GC211_note.md) showed why degeneracy alone is insufficient.

## What I would investigate next

Start with the eight-component candidate on the original primal and dual cells. Ask whether the two fields are independent physical excitations, two descriptions of one excitation, or extra modes supplied by hand. Derive the local quadratic energy and state count before comparing spectra. If the variables are redundant, remove the redundancy and retest pairing. If independent, identify a physical rule forbidding unequal local energies. Without one, the observed pairing is conditional. This addresses GC174W’s counting objection before spending effort on larger networks.

## Reproduction and scope

Run [python src/exgc213.py](../../src/exgc213.py) followed by [python src/exgc213_recompute.py](../../src/exgc213_recompute.py) with NumPy and SciPy. The first uses [GC174T helpers](../../src/exgc174t.py). The independent calculation uses different random local frames, ambient rotations, explicit exterior-power minors and one simultaneous system for all vertices, without a spanning tree. On the first 16-point sample of each dimension it recovered all predicted nullities. The largest difference in the reported spectral gap was 1.6 × 10⁻¹⁴ or less. The explicit three-form transport commuted with the star to 1.3 × 10⁻¹⁵.

These tests cover specified oriented, Euclidean representations, scalar edge weights and local operations. They do not exclude other internal spaces, nonlocal symmetries or other signatures. The eight components live at each vertex. This does not construct a discrete duality between different physical cells, and no π flux, current, gravitational coupling or expansion was measured.

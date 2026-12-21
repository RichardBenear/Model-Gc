# EX-GC159-P6 — Which volume does the counted vacuum use?

2026-12-20 · CVM · Exploratory analytical audit · ChatGPT / Codex · 0 simulation core-hours

**Decision.** Keep the original link-derived weights as the reproducible baseline. Keep the P5 mass-only rescaling as a sensitivity check. It changes the masses relative to the links. A common rescaling of the two parts preserves the signed determinant response exactly. Neither intervention establishes the physical measure. The uniform shear response survives when the total reconstructed volume is already conserved to roundoff.

[Arithmetic](../../../src/exgc159p6.py) · [Audit results](audit.json) · [Per-set comparison](by_seed.csv) · [Log](../../../archive/explore_LOG_to_2026-12-21.md)

## 1. The rule and the implementation

The [GC128 plan](../../../spec/EX-GC128_plan.md) starts with a fixed volume per event, a common rule in proper units, and a sum of contributions over events. It also describes counting in a prescribed region as a statistical volume estimate. These statements can coexist if they refer to different objects.

| Quantity | Meaning | What is fixed? |
|---|---|---|
| $v_0 N$ | Volume assigned by counting a set of N events | Exact in the literal counting convention for that set |
| $V_g=\int\sqrt{\det g}\,d^4x$ | Proper volume of the prescribed Euclidean box | $L^4$ for every P5 deformation because the input determinant is one pointwise |
| $V_D=\sum_i V_i$ | Numerical integration measure assembled from links | Defined locally by the code. Its agreement with $V_g$ is a separate geometric test. |
| Spatial volume of a geodesic ball | Jacobson comparison on a slice | Requires a separate readout. No total above fixes it. |

In units with $v_0=1$, [P5](../../../src/exgc159p5.py) draws $N\sim\mathrm{Poisson}(L^4)$ once, then retains N while moving the points. Thus initially $\mathbb E[N]=L^4$ and $\mathrm{Var}(N)=L^4$. The relaxed process has correlated positions. Its fixed total count does not enforce a fixed count in every local region.

In [P2d](../P2d/records.json) all 23 point sets had $N\ne L^4$. The fractional count discrepancy ranged from −4.55% to +12.89%. One L4 set had 289 events in a prescribed volume of 256. Its mean reconstructed volume per event was 0.886. The smallest recorded cell across P2d was 0.635. A universal assignment of one unit to each point cannot simultaneously equal all these reconstructed cell volumes in these units. This count scatter is distinct from the parts-per-million change in reconstructed volume when bending one fixed sample.

**Interpretation.** A point can be a quadrature node representing a variable region, or an elementary event with an identical contribution to the measure. The actual spinor code uses variable regions. The equal-count postulate alone does not derive that choice. If every event is meant to have a literal unit cell, fixing N alone still leaves the local problem. Even at $N=L^4$, ordinary random Voronoi cells generally differ in volume. The [GC128 notes](../../EX-GC128/EX-GC128_note.md) also record scattering with count-only weights.

## 2. What the source actually enforces

The [GC147 geometry](../../../src/exgc147.py) averages dual facet contributions from the two endpoint stars, treating an absent side as zero. Write the resulting weight as $A_{ij}$ and the edge length as $\ell_{ij}$. The [GC137b operator](../../../src/exgc137b.py) uses the same A in spinor hopping and the Wilson term. In four dimensions,

$$
V_i=\frac18\sum_{j\sim i} A_{ij}\ell_{ij},\qquad
V_D=\frac14\sum_{\text{undirected edges }ij} A_{ij}\ell_{ij},\qquad
K_m=T(A,n,U)+mM,\quad M=\mathrm{diag}(V_i)\otimes I_4 .
$$

Here T contains **all** mass-independent terms and is linear in the facet weights at fixed directions and transport. Both volume identities hold for the raw code by construction, even with missing sides. The second is obtained by summing the first and counting each edge twice. It does not imply $V_D=L^4$.

For an ordinary flat Voronoi cell, each face forms a pyramid of height $\ell/2$ from its generating point. Its volume is $A\ell/8$. A complete periodic tiling therefore gives the correct global sum. In a curved build the [GC139 geometry](../../../src/exgc139.py) constructs stars in separate local tangent frames. These need not be a single exact partition of the manifold. A flat pyramid formula in each frame has no general guarantee of integrating the true curved volume. P5 recorded up to five one-sided links per build. Those observations motivate a partition check but do not isolate the cause of all drift.

### A constant-field check and a stronger claim that fails

For a flat constant test spinor in a common frame with periodic test transport, the Wilson differences vanish and the hopping contribution is proportional to $\gamma\cdot\sum_j A_{ij}n_{ij}$. A closed polytope has zero net outward normal weighted by area. Thus $K_m\psi=mM\psi$ in this control. A global constant spinor is generally inadmissible with the production antiperiodic cycles. Test closure locally or with a separate periodic control. The archived totals cannot check individual normal sums.

The [older GC137 helper](../../../src/exgc137.py) describes the tensor $\sum_j A_{ij}\ell_{ij}n_{ij}n_{ij}^T/(2V_i)$ as exactly the identity for a Voronoi cell. Its **trace** is exactly four for unit normals. The full local identity needs more conditions. In two dimensions take the cell of the origin with neighbours $(-2,0),(0,-2),(1,1)$. It is the triangle $x,y\ge-1$, $x+y\le1$, area $9/2$. Its tensor is

$$
\frac1{9}\begin{pmatrix}9&3\\3&9\end{pmatrix}.
$$

Taking the Cartesian product with two unit intervals gives a four-dimensional Voronoi counterexample with the same off-diagonal entry. The missing terms are tangential face-centroid offsets in the divergence theorem. Thus local anisotropy is not, by itself, evidence of a volume failure. The helper is not the P5 production readout. Earlier results are unchanged.

## 3. Why the volume correction reverses the sign

Let $s=V_g/V_D$. Holding the mesh and all links fixed while replacing $V_i$ by $sV_i$ gives

$$
T+m\,sM=K_{sm}.
$$

This is **exactly a geometry-dependent change in the mass parameter for every flavour**, including the regulators, relative to the unchanged links. It breaks the raw local link-volume identity wherever $s\ne1$. In normalized form the kinetic term becomes $M^{-1}T/s$. This is why interpreting the P5 change as a simple unit conversion would be misleading.

For $W=\sum_a w_a\log|\det K_{m_a}|$ on nonsingular matrices, the derivative at $s=1$ is $\sum_a w_a m_a\,\mathrm{Re\,Tr}(K_{m_a}^{-1}M)$. This need not vanish just because the weights sum to zero. A small change of s at second order in strain can therefore create a finite apparent stiffness.

**Cross-check across profiles.** For each matched seed use the median of 12 mixed-deformation slopes from [P4 raw](../P4/records.json) and [P4 rescaled](../P4/volume/records.json). The slope is the change in signed log determinant divided by $s-1$. Multiply it by the P5 finite differences of $s-1$ for the mean-free band response $J=H(b,b)-2H(u,b)/p+H(u,u)/p^2$, where p is the number of translated bands. Set the correction to zero for the flat and uniform-only calls as implemented in P5. The prediction uses only P5 volume sums, not P5 mass-rescaled determinants. Compare afterward with the [P5 records](../P5/records.json).

| Side | Raw J | Mass-only J | Predicted change | Observed change |
|---|---:|---:|---:|---:|
| 4 | +0.046184 | −0.263680 | −0.309858 | −0.309864 |
| 5 | +0.043463 | −0.558128 | −0.601583 | −0.601591 |

These are averages over seven matched point sets and 62 positions, with equal weighting by set within size. Across individual positions the mean absolute prediction error was 0.0000331 and the maximum 0.000169. This transfers between different profiles on the **same seeds**, not independent realizations. It explains the shift, not which sign is physical.

## 4. A joint normalization identity

At fixed reconstructed lengths, directions and transport, multiply **every** facet weight and mass volume by the same positive s. This preserves the algebraic link-volume identity and yields $K'_m=sK_m$. The [P5 spectrum](../../../src/exgc159p5.py) has weights $1,-2,9/7,-2/7$, summing exactly to zero. Consequently

$$
W'-W=4N\log(s)\sum_a w_a=0.
$$

The equality holds separately at every geometry, including when s varies with strain, so every finite difference is identical. This is an analytical control. It was not another simulation. It does **not** make scaled facets the actual geometric faces at fixed lengths, nor repair local quadrature errors. It rules out a common overall operator factor as the cause of the P5 sign change.

A related local identity uses a change of spinor variables. With positive volumes, $D=M^{-1/2}$ gives $DK_mD=DTD+mI$. The change to each log determinant is $2\log|\det D|$, independent of mass, so the weighted sum is unchanged. This is an exact route to an equal diagonal mass term **provided the links and Wilson diagonal transform too**. It does not prove that a physical event owns one geometric unit of volume. The geometry remains in the transformed kinetic operator.

## 5. Can volume conservation eliminate uniform shear?

**No, by itself.** In 69 archived P2d flat and uniformly sheared configurations the largest relative total volume error was $3.33\times10^{-16}$. In the seven primary P5 sets the absolute uniform response ranged from 0.190 to 0.773 despite flat volume closure. The P5 driver copied the uniform log determinants into the sensitivity arm, so equality of those two columns is not independent evidence. The measured volume sums and raw responses supply the check.

A pure term proportional to total volume gives no response on this path. Transport, lengths, facets, finite torus periods and the particular point arrangement can still contribute. This is consistent with [GC121](../../EX-GC121/EX-GC121_note.md) and the [finite-period comparison](../uniform_sensitivity.md). No bulk shape coefficient or Jacobson entropy balance follows from this result.

## 6. Recommended next discriminator

Before a larger scan, use one matched flat, uniform and curved family. For the P5 metric the exact coordinate volume density is one. Independently assign a periodic grid of quadrature points to their nearest events by proper distance. Refine the grid with shifted origins and verify distance comparisons near ties. The cell volumes then sum to the box volume by partition. Check the implied face measures and oriented fluxes against the same partition. For a shared physical face use its integrated normal and appropriate transport. A mass-only swap cannot decide the test.

Freeze the comparisons before computing W. Check total volume, local mass integration of constant and smooth test fields, flat constant-spinor closure and local face mismatch, and require convergence of the **second variations** as the partition is refined. The two exact normalization identities above are useful zero-change controls. If different converged discretizations still disagree, the microscopic rule needs an explicit choice of measure. Do not choose it by the sign of the gravitational response.

Run the arithmetic script from a new output directory with the repository script path. No third-party packages or simulation workers are needed. Inputs for this audit were verified against the repository archives. No Einstein equation, entropy maximization or external G was used. PI closure remains open.

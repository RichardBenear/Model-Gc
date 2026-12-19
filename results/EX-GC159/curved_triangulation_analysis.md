# EX-GC159-C — Intrinsic curvature and boundary entanglement

EXPLORATORY, analytical, 0 core-hours. ChatGPT / Codex. PI closure remains open.
[Plan](../../spec/EX-GC159_plan.md) · [Previous candidate](fixed_volume_entanglement_analysis.md)

## Result

A matter-dependent weight selects positive intrinsic curvature in a fixed-area triangulated disk.
The disk's boundary length and its boundary entanglement at a given source are insensitive to this
interior change. Meanwhile the source changes the physical entanglement to first order. The
candidate therefore supplies no compensating boundary response. A geodesic disk on the same
local cone does have a perimeter response at fixed area. The choice of region is decisive.

## Geometry from a single interior flip

Start with a fan of six equilateral triangles of side \(a\), an interior vertex \(o\), and
boundary vertices \(b_0,\ldots,b_5\) in cyclic order. Replace the interior edge \(o b_0\) by
\(b_5 b_1\) and replace the two incident triangles accordingly. Keep all lengths equal to \(a\)
in the new triangulation. This is an intrinsic change of edge relations. Holding the old planar
vertex positions would give the new edge a different length.

| Observable | Fan | After flip |
|---|---:|---:|
| Triangles | 6 | 6 |
| Unique edges, including boundary | 12 | 12 |
| Spatial area of the patch | \(3\sqrt{3}a^2/2\) | \(3\sqrt{3}a^2/2\) |
| Boundary length | \(6a\) | \(6a\) |
| Central angle deficit | \(0\) | \(\pi/3\) |

The center goes from six triangles to five. The interior angle at \(b_0\) decreases from
\(2\pi/3\) to \(\pi/3\), and the interior angles at \(b_1,b_5\) each increase from \(2\pi/3\)
to \(\pi\). Thus the sum of the boundary exterior angles falls by \(\pi/3\), compensating the
central deficit in the disk Gauss–Bonnet identity. This is curvature in two spatial dimensions,
with no four-volume or Lorentzian geometry assigned.

## Rule and entanglement

Assign a disjoint dimer to every edge in the patch, including its boundary edges.
Each dimer has one orbital in each of the two incident triangles, using an exterior triangle
at a boundary edge. Each triangle has separate orbitals for its different edges.
At fixed geometry each dimer holds one excitation in the ground state of
\(H_e=(\Delta_e/2)Z-JX\), with \(J>0\). Its ground energy is
\(E(\Delta_e)=-\sqrt{\Delta_e^2+4J^2}/2\).
Use the same source rule on both geometries: a marked boundary vertex \(b_0\) reduces the
detuning on all incident edges from \(\Delta>0\) to \(\Delta-q\), with \(0<q<\Delta\).
Compare the two geometries by minimizing the matter ground energy. This is an assumed
static selection prescription with no bare gravity or entropy term. Hopping here connects
adjacent triangles. This is a control for curvature feedback, with spacetime nonlocal
propagation outside its scope.

There are three affected edges in the fan and two after the flip. Every other dimer
has identical energy in both geometries. Consequently
\[
E_{\mathrm{fan}}-E_{\mathrm{flip}}
= E(\Delta-q)-E(\Delta)
= \frac{\Delta q}{2\sqrt{\Delta^2+4J^2}}+O(q^2)>0.
\]
The source selects the curved interior. At zero source the geometries are degenerate.
The finite topology jump therefore supplies no continuous weak-source curvature coefficient.

Trace out all exterior orbitals. Every interior dimer remains pure within the subsystem.
Each crossing dimer contributes the binary entropy \(F(z)\) with
\(z=\Delta_e/(2J)\) and \(p=(1+z/\sqrt{1+z^2})/2\). Thus for **either geometry**
\[
S_{\rm ent}(q)=4F(\Delta/(2J))+2F((\Delta-q)/(2J)),\qquad
F'(z)=-\frac{\operatorname{arsinh}(z)}{(1+z^2)^{3/2}}.
\]
The two affected boundary edges persist through the flip. At zero source the entropy
derivative is \(-F'(\Delta/(2J))/J>0\). The entropy difference between geometries is exactly
zero at every source strength in the specified interval. This is quantum reduced-state entropy
of a product of pure dimer states. No configuration counts are substituted for it. Simultaneous
relabelling of triangles, edges and the marked vertex leaves the result unchanged.

The discrete entropy difference alone would give a spurious pass if interpreted as equilibrium:
the boundary observable is blind to the available geometry variation, and the first-order
source change is uncompensated. This applies to any interior flip with the boundary dimer states
held fixed in the product-dimer rule. It is not an obstruction to entanglement redistribution
in a correlated quantum state, or to region definitions that move the cut.

## Same geometry, different region

For a geodesic disk centered at \(o\) and contained in its incident triangles, the local cone
has total angle \(\beta=2\pi-\delta\). At radius \(r\), the spatial area and perimeter are
\(V_\Sigma=\beta r^2/2\) and \(P=\beta r\). Eliminating \(r\) gives
\[
P(V_\Sigma,\delta)=\sqrt{2(2\pi-\delta)V_\Sigma},\qquad
\left.\frac{\partial P}{\partial \delta}\right|_{V_\Sigma,\delta=0}
=-\frac{P(V_\Sigma,0)}{4\pi}.
\]
Choose \(V_\Sigma<5\pi a^2/8\) so either equal-area disk is contained within the
corresponding star. The flipped-to-flat perimeter ratio is exactly \(\sqrt{5/6}\).
The six-triangle patch used for the dimer trace is topologically a disk, but its boundary is
held fixed by the allowed moves and does not track this geodesic circle. The perimeter
calculation assigns no quantum entropy to the geodesic disk. Its curved cut runs through
cells, while the current model assigns orbitals to whole triangles.

Even a polygonal disk can give a varying boundary without subcell cuts. For \(n\) congruent
isosceles triangles joined at a center with total angle \(\beta\), allow the radial lengths
to vary to keep their total area \(V_\Sigma\) fixed. Elementary triangle geometry gives
\(P_n^2=4nV_\Sigma\tan(\beta/2n)\), which approaches \(2\beta V_\Sigma\) as \(n\) increases.
This supplies an independent geometry benchmark for a future rule with variable edge lengths.
It prescribes the geometry family and contains no rule for which member matter selects.

## Disposition

The candidate has a curvature readout and a matter-dependent preference, but its frozen cut
fails the nontrivial entropy-balance test. The energy comparison gives two ordered values,
with no relaxation law or stability test of propagating modes. Neither a continuous response
to energy–momentum nor an independent Newton coupling is obtained. A numerical run of
these two configurations would repeat the exact comparisons.

A candidate that carries this question further needs a region defined by the geometry,
a quantum subsystem associated with that region under changes of geometry, and an independent
rule that selects geometry and gives a weak-source response. The cone and polygon formulas
provide readout checks for the region definition. The entropy balance remains an output
to test.

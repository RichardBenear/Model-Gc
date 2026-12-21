# EX-GC162 — What already moves in the Delaunay–Voronoi vacuum?

21 December 2026 · Codex · Exploratory retrospective audit · [Source snapshot](https://github.com/RichardBenear/Model-Gc/tree/34e51a4b260a34b434a7b896e4e9ba70bbc78a34) · No new production run, model, rescoring or PI closure

**Decision. Reuse the intrinsic geometry. Start with cell shape as a measured property of the moving points. Defer independent microscopic frames.** The existing code already changes point positions, rebuilds local geometry and transports spinors. The missing evidence is a physical law of motion and a measurement that separates a robust cell deformation from a change of coordinates, neighbours or axis conventions.

This audit concerns the records and code linked below. “Unmeasured” means I found no such measurement in these tests. The earlier [status baseline](../../CVM_research_status.md) and frozen experiment verdicts stand. The checks below are retrospective. They do not freeze thresholds for a new simulation.

## 1. What moved, and who decided how it moved?

| Archive | Varied or solved | Supplied or held fixed | What it establishes |
|---|---|---|---|
| [GC127](../EX-GC127/EX-GC127_note.md) and [GC129](../EX-GC129/EX-GC129_note.md) | Static clock and spatial metric variables on labelled cells | Connectivity, matter construction, volume constraint and treatment of the uniform term | Genuine geometric response can occur without moving point centres. The reported GC127 clock result used local normal ordering by cell shape. |
| [GC128](../EX-GC128/EX-GC128_note.md), [GC133](../EX-GC133/EX-GC133_note.md) | Shape and coordinate changes, with intrinsic versus frozen connectivity controls | Prescribed metrics and event samples | In 1+1 dimensions the intrinsic construction strongly suppresses a spurious coordinate cost. GC133 A3 failed as scored, with a reference-triangulation issue identified later. |
| [GC136](../EX-GC136/EX-GC136_note.md), [GC137](../EX-GC137/EX-GC137_note.md), [GC139](../EX-GC139/EX-GC139_note.md) | Local neighbours, dual facets, lengths, volumes and transport derived from points and metric | Metric, spinor prescription and sampling law | Frames and transport already exist. A local choice of basis is physically redundant. |
| [GC141](../EX-GC141/EX-GC141_note.md) | Coordinates of a paired 4D flat geometry in shift and longitudinal tests | Physical sample and intrinsic geometry in the coordinate comparison | Coordinate covariance to integration accuracy in the tested channels. The shift residual was at most $9\times10^{-8}$ per flavour. No physical trajectory was measured. |
| [GC151](../EX-GC151/EX-GC151_note.md) | Actual relative point positions in response to repulsion, separately for each probe | Input geometry, initial draw, radius, repulsion, iterations and step size | A change of the point configuration is possible. G1 passed, G2 and G3 failed. The relaxed ripple statistic was $+0.38\pm0.40$ (SE). |
| [GC159 P2a](../EX-GC159/paired_relaxation.md), [P2b](../EX-GC159/numerical_geodesic_pilot.md), [P2c](../EX-GC159/uniform_sensitivity.md) | Update rule, geodesic integration, shear and trace probes | Same initial points in each paired comparison | How points are moved affects the measured response. The correction restored coordinate agreement in tested flat cases. |
| [P2d](../EX-GC159/P2d/README.md), [P3](../EX-GC159/P3/README.md), [P4](../EX-GC159/P4/README.md), [P5](../EX-GC159/P5/README.md), [P6](../EX-GC159/P6/README.md) | Uniform, ripple and localized probes, averaging and volume conventions | Independent reconstructions for each deformation or archived paired records | Sample-dependent response survives. Neither averaging nor total volume conservation determines its origin. |

### Two different neighbour lists

The [GC151 implementation](../../src/exgc151.py) starts each relaxation from a copy of the input points. It searches periodic near pairs and uses a supplied pair cost $(1-d/1.15)^4$ for geodesic distance $d<1.15$. It takes 150 simultaneous steps of size 0.05. A pair can enter or leave this radius without any Delaunay flip. A Delaunay edge can also change without a crossing of that radius.

The [GC139 builder](../../src/exgc139.py) reconstructs local stars in tangent coordinates, combines dual facet estimates, and stores edge identities with periodic offsets, lengths, endpoint normals, rotations and spin lifts. Its reconstructed site measure is

$$V_i=\frac{1}{2d}\sum_{j}\ell_{ij} A_{ij},$$

where $d$ now denotes dimension and $A_{ij}$ the dual facet measure. These are derived geometric quantities. [GC141's driver](../../src/exgc141_run.py) checks such quantities as incomplete stars and dropped geodesics. [P2d](../../src/exgc159p2d.py) and [P5](../../src/exgc159p5.py) rebuild from shared seeds. The shear sequence is a set of alternative experiments on a sample.

**Consequence.** The active-pair differences recorded in [P2a code](../../src/exgc159p2a.py) cannot be read as Delaunay flips. An edge appearing in a different periodic image is also insufficient evidence of a physical reconnection. Compare images after matching the point representatives and periods.

### Size of the update effect

GC151 used a coordinate covector as a displacement. P2a raised the index with the inverse metric and used the geodesic endpoint. The corrected search also widened the nonlinear candidate radius. After 150 updates, the worst longitudinal displacement mismatch dropped from 0.26597 spacing units to $1.25\times10^{-14}$ in the exact-map tests. Raising the index alone left 0.003448. [P2b's numerical implementation](../../src/exgc159p2b.py) changed one L8 signed uniform response from −0.785577 to −2.235266. This single comparison shows sensitivity, without establishing a population shift.

I independently regrouped [P2d locations.csv](../EX-GC159/P2d/locations.csv) by side, using one mean per point set. The 69 trace probes supply 23 point-set observations. With sample standard deviation $s$ and interval $\bar y\pm t_{0.975,n-1}s/\sqrt n$, the results reproduce the archive.

| Side | Sets | Mean total | Individual 95% interval |
|---:|---:|---:|---:|
| 4 | 6 | 0.0924 | [−0.5194, 0.7042] |
| 5 | 6 | 0.4078 | [−0.3371, 1.1528] |
| 6 | 6 | 0.7954 | [−0.5136, 2.1043] |
| 8 | 5 | −1.6726 | [−5.5522, 2.2070] |

All four include zero and the finite-period reference. No inference of an exactly absent bulk term follows. The CSV stores summary responses, so measuring individual shapes requires recovering or reconstructing geometry.

## 2. Were cell rotations, shape modes or persistent defects measured?

**Cell shape.** The studies measured imposed shear, metric components, volume, mesh quality and field responses. I found no time series of individual Voronoi central moments, freely oscillating cell orientations or associated natural frequencies. [GC130](../EX-GC130/EX-GC130_note.md) and [GC131](../EX-GC131/EX-GC131_note.md) probed labelled frame rotation and connection costs. [GC135](../EX-GC135/EX-GC135_note.md) and [P23](../EX-GC159/P23/README.md) addressed metric dynamics. [GC143](../EX-GC143/EX-GC143_note.md) studied Maxwell dispersion. Those observables answer different questions.

**Topology.** [GC08](../EX-GC08/EX-GC08_note.md), [GC12](../EX-GC12/EX-GC12_note.md) and [GC13](../EX-GC13/EX-GC13_note.md) provide a lift rule, conserved texture examples and exchange-loop tests on a prescribed frame graph. [GC161](../EX-GC161/README.md) fixed six neighbours. GC136 observed Delaunay relinking noise under strain. None of these establishes an invariant carried through changes of the random triangulation. A local flip can retriangulate the same region while preserving its topology. A persistent defect requires a defined order parameter, a surrounding loop or surface and a verified invariant through allowed moves.

### Why the cell axes need a separate test

For a flat cell of volume $V_i$ and centroid $c_i$, measure

$$Q_i=V_i^{-1}\int_{C_i}(x-c_i)(x-c_i)^T\,dV,\qquad S_i=Q_i/\mathrm{tr}(Q_i)-I/d.$$

Use unwrapped local cells. On curved geometry first specify the tangent-space construction and measure. The edge-volume formula alone does not determine the second moment. A facet-normal average is a different observable.

A rectangular 3D Voronoi box of side lengths $b_1,b_2,b_3$ has $Q=\mathrm{diag}(b_1^2,b_2^2,b_3^2)/12$. Even with all sides distinct, changing the signs of any two axes leaves Q unchanged. Thus one cell gives four right-handed representatives of the same ordered axes. A half-turn about one principal axis is invisible to Q. When two sides become equal, directions in that plane become undetermined. Exchanging their length order can swap the sorted axes under arbitrarily small strain. An apparent rotation can therefore arise without any twist of a material frame.

**Implication for GC08.** Its oriented short-lift rule cannot be imported by feeding it sorted eigenvectors. Deriving directed axes from additional geometry or defining topology directly for unoriented axes are different proposals. Also, GC141 uses four Euclidean dimensions. A 4D moment has four principal axes. A 3D spatial frame requires an explicit slicing or clock prescription. Start with dimension-independent tensor comparisons and disclose any later slicing.

## 3. Does counting give these points a physical clock?

GC128 gives relative weights once proper local quantities and the event measure are specified. P6 separates assigned event count, prescribed metric volume and reconstructed quadrature volume. The GC151 repulsion and its update rate were additional choices. [P11](../EX-GC159/P11/README.md) tested conservative exchange in a separate connection model.

A simple underdetermination check uses the same static energy $E(X)$ in a local Cartesian patch. Both $\dot X=-\mu\nabla E$ and $M\ddot X=-\nabla E$ have the same stationary configurations. At positive curvature $\lambda$ of E, the first gives decay rate $\mu\lambda$ and the second an oscillation frequency $\sqrt{\lambda/M}$. The count and static cost alone choose neither law. No physical inertia, frequency or speed follows from sweep count. A measured response to a prescribed metric also leaves open how the excitation sources that metric.

## 4. Decision for the physical-grain proposal

| Question | Evidence applicable to the proposed model |
|---|---|
| Coordinate independence | Strong tested precedent in GC141 and P2a. Recheck any new cell observable. |
| No spurious graviton mass | [GC137](../EX-GC137/EX-GC137_note.md) constrains an extensive shape term with signed weights. GC151 and P2d leave the relaxed bulk question open. |
| Uniform vacuum energy | Volume-preserving shear cannot measure a pure volume term. A separate volume probe or explicit constraint is required. |
| One positive gravitational coupling | [GC140](../EX-GC140/EX-GC140_note.md) was a limited 2+1D comparison with two failed gates. [GC155](../EX-GC155/EX-GC155_note.md) and [GC158](../EX-GC158/EX-GC158_note.md) distinguish spacing from finite-box effects. No joint determination for physical moving grains. |
| Direction dependence | GC143 is a useful field control with an F5 miss. It does not bound cell or gravity modes. |
| Second prediction at fixed parameters | No independent prediction from the same unregulated moving-cell law was identified. |

These are evidence assessments across different constructions. They cannot be combined into one successful model.

## 5. Recommended first measurement, pending a separate plan

1. **A — existing geometry.** Reconstruct a small paired flat sample with preserved event IDs. Validate Q on boxes with known side lengths, then repeat the GC141 flat coordinate pullback with points and periods paired. Compare volumes, spectra and tensors transported into the same basis. Check incomplete stars, periodic images and integration error before interpreting any difference.
2. **B — derived shape.** On the same initial events compare fixed and intrinsically relaxed points under positive and negative physical shear with fixed coordinate periods. Record the tensor S, eigenvalue gaps and the sign-independent local mismatch $\|S_i-R_{ij}S_jR_{ij}^T\|_F^2$, with $R_{ij}$ mapping j into i. Retain near-degenerate cells in tensor statistics. Separately log active pairs, Delaunay edge changes and vanishing facet measures. Split stable-neighbour and changed-neighbour contributions. Use point-set replication for uncertainty.
3. **Decision.** If the pure-coordinate control fails, repair the readout. If the signal depends only on axis conventions, discard the rotation interpretation. A reproducible shear response with stable connectivity would justify investigating a collective shape variable. It would establish a static response only. Before a dynamics claim, specify a physical evolution law and an independent prediction. Before a topology claim, define a defect observable invariant under frame conventions and benign flips.
4. **C — independent frames.** Defer unless a specific missing property requires extra state and the new proposal predicts a measurable difference from A/B. Freeze tolerances, uncertainty rules and compute budget before a numerical study.

No new simulation was launched. The only fresh numerical work was the point-set aggregation above.

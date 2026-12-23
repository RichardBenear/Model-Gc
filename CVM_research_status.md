# CVM research status and open questions

**Version 0.3 · 21 December 2026 · [initial review](review/CVM_research_status_claude_review.md) · [second review](review/CVM_status_v0.2_and_P25_claude_review.md)**  
Prepared by ChatGPT / Codex. Covers GC01–GC163E, including GC159 through P26 and the GC160 addendum. This revision records existing results and PI decisions. It changes no scores and authorizes no runs.

**Current assessment.** CVM reproduces several features of gravity in controlled settings. The central open problem is to derive a localized particle’s mass, inertia and gravitational field from the same microscopic rules. Random geometry has strong support as a way to suppress an artificial preference for a particular shape. That leaves open why matter changes geometry.

**Study status.** The PI closed GC160 with its addendum and [GC163A–E](https://github.com/RichardBenear/Model-Gc/pull/219). GC163F was deferred before any run. GC159 remains open. Reports exist for GC161 and GC162, with PI closure unverified.

Use the [roadmap](RESEARCH_ROADMAP.md) for priorities and the [catalog](RESEARCH_CATALOG.csv) for study records. Before proposing work, follow the [prior-work check](AGENTS.md). Search reports and archives when a catalog search returns few matches.

## The decision this history supports

**Choose the operator before choosing the point set.** Use B for intrinsic geometry and controlled convergence, A for existing nonlinear and real-frequency work, and C to determine what a finite box should reproduce. Before repeating a coordinate test, identify the new observable or change in construction.

| Reference | Definition | Evidence and limit |
|---|---|---|
| A · labelled lattice | Dirac–Kähler / Whitney cells, spinor vertex where specified, signed Pauli–Villars (PV) spectrum and local normal ordering by shape in the main metric tests | [GC129](src/exgc129.py) and GC132/135 supply nonlinear static and continued dynamics. Compare smaller mass scales when studying residuals. The full-scale constraint defect is measurable. |
| B · intrinsic spinor geometry | [GC139](src/exgc139.py) and [GC147](src/exgc147.py) use geodesic cells, Voronoi weights, spin transport and a Wilson term. [GC155](src/exgc155.py) places this operator on regular points. | Reference for coordinate freedom. For response comparisons use [GC153 pairing](src/exgc153_run.py) and test resolution against GC157. GC157’s accuracy at maximum mass times spacing ≤ 0.15 depends on the observable. In GC163E the two uniform-shear errors at 0.15 were 5.2% and 7.5%. Random points and regular points can both implement B. No demonstrated real-time dynamics on random events. |
| C · continuum | Matched continuum calculations for the same masses, periods and wavelengths | A benchmark for B. The long-wavelength Einstein estimate is a further limit. |

Record operator, point distribution, regulator signs and weights, mass scale, subtraction and observable with every comparison. Regulator signs in a determinant sum and averaging opposite masses are different operations.

[P25](results/EX-GC159/P25/README.md) finds that correct counting can coexist with a mass-generating interaction in a comparison model with a supplied attraction and a new regulator prescription that fixes the scale. [P26](results/EX-GC159/P26/README.md) finds that the local torsion mechanism falls short in a matched continuum comparison. The leading open question is whether one set of microscopic rules can produce a localized massive excitation, its inertia and its gravitational response. No single construction below demonstrates all three together with stable gravitational dynamics. In particular, a clock derivative measures how a prescribed geometry affects an excitation. To establish gravitational sourcing we also need the geometry produced by that excitation.

### Where to look before proposing another run

| If the proposal is to… | Read first | What would add information? |
|---|---|---|
| Test whether randomness removes a graviton-mass-like term | [GC133E](results/EX-GC133/stageE/EX-GC133E_note.md), [GC137](results/EX-GC137/EX-GC137_note.md), [GC151](results/EX-GC151/EX-GC151_note.md), [GC163E](results/EX-GC163E/README.md) | GC137 already tested four-dimensional spinors. Reopen GC163F only for conflicting evidence or a specific need for a tighter bound. |
| Introduce microscopic frames or moving cells | [GC08](results/EX-GC08/EX-GC08_note.md), [GC161](results/EX-GC161/README.md), [GC162](results/EX-GC162/README.md), [GC163D](results/EX-GC163D/README.md) | Identify a measurable property independent of axis conventions and a physical rule for its evolution. |
| Generate mass by torsion exchange | [P26](results/EX-GC159/P26/README.md), [GC160 and addendum](results/EX-GC160/EX-GC160_note.md) | A conclusion about onset requires the leading eigenvalue of the full linearized gap equation or a valid bound. |
| Let cell shapes and clocks adjust | [GC127](spec/EX-GC127_plan.md), [GC134](results/EX-GC134/EX-GC134_note.md), [P17](results/EX-GC159/P17/README.md) | Derive the missing mean-shape condition or support a localized source without external balancing forces. |
| Move points while preserving the same physical geometry | [GC141 driver](src/exgc141_run.py), [paired relaxation](results/EX-GC159/paired_relaxation.md) | Test a genuinely new update or a curved background with an independently checked physical observable. |
| Add the photon vacuum | [GC142](results/EX-GC142/EX-GC142_note.md), [P22](results/EX-GC159/P22/README.md) | Establish a common field content, regulator and observable before comparing magnitudes. |
| Determine whether the clock is a constraint | [GC132](results/EX-GC132/EX-GC132_note.md), [GC135](results/EX-GC135/EX-GC135_note.md), [P23](results/EX-GC159/P23/README.md) | Compare the half-scale continuation in A or directly test physical modes on intrinsic random points in B. |
| Recover the Einstein coefficient | [GC154](results/EX-GC154/EX-GC154_note.md), [GC158](results/EX-GC158/EX-GC158_note.md) | Separate approaching the finite-box continuum answer from reaching the long-wave, large-volume limit. |
| Generate mass from the vacuum | [GC100](results/EX-GC100/EX-GC100_note.md), [GC128](results/EX-GC128/EX-GC128_note.md), [P20](results/EX-GC159/P20/README.md), [P25](results/EX-GC159/P25/README.md) | Derive the dynamical variable and coupling in the signed intrinsic theory. |

## What moved in each construction?

1. **A. Labelled cells with variable metric.** Connectivity stays fixed. The clock, proper link lengths, cell shape, frame and connection can change according to the study. GC127 freed the static scalar components at fixed proper volume. GC129 and GC134 tested nonlinear response. Calling this a rigid geometry would be misleading.
2. **B. Intrinsic geometry (here on random points).** GC139–141 used geodesic geometry to construct cells and spinor transport. GC141 compared the same physical sample in straight and wavy coordinates. It tested a transverse shift and a longitudinal re-spacing. The [archived residual](https://github.com/RichardBenear/cvm-induced-gravity/blob/main/data/metric/gc141_results.json) was about 0.000052 of the tensor response after regulator sums. This supports coordinate independence in the tested cases to integration accuracy. It does not demonstrate motion in physical time.
3. **Point relaxation.** GC151 changed the point arrangement. GC159-P2a showed how a coordinate-dependent update can spoil the comparison even when the underlying geometry is sound. Raising the force index and following a geodesic restored agreement on the tested flat pullbacks. Relaxation steps do not establish a physical time law either.

GC141 and P24 therefore answer different questions. P24 sampled a coordinate shear on the regular Whitney lattice and found a residual. It did not invalidate the intrinsic construction. The strength of the GC141 result comes from the geometry-dependent construction and paired comparison. Randomness alone was insufficient in the earlier approximate construction.

## Evidence by stage

### Origins and reference models · GC01–83

The [exploration history](paper/Exploration_History_v0.8.md), especially §§3–12 and Appendix A, indexes the early studies. The [repository overview](README.md) distinguishes the inherited MG195 verdicts from the exploratory work.

| Studies | What survived | Limitation |
|---|---|---|
| GC01–16 | Conserved sourcing produced an unscreened field and inverse-square drift. Lattice knots carried stable degree and spin-like topology. | Drift is a velocity response. Universal acceleration and quantum spin did not follow. The original material response varied with type and binding. |
| GC17–26 | Absorption from a medium exposed drag and a preferred rest frame. A frame-free scalar reference model linked rest energy, inertia and gravitating binding energy. | The reference coupling was chosen. Scalar gravity failed the light-bending requirement. |
| GC27–35 | Shared geometry with clocks, shift and edge lengths reproduced important static and linear benchmarks. | Geometry or action rules already encoded substantial gravitational structure. |
| GC36–83 | Event counting connected clocks, signals, light bending, moving sources and stress. | Some successes depended on declared couplings, including the shift normalization. They do not independently derive the gravity dynamics. |

### Induced vacuum, sources and constraints · GC84–135

- **GC84–123.** The counted matter vacuum supplied a measurable response without an explicit bare gravity action in the induced calculations. In the [paper's static tests](https://github.com/RichardBenear/cvm-induced-gravity/blob/main/paper/main.tex#L246-L397), GC92 predicted planar interactions within 0.75% over tested cases. GC95 found roughly inverse-square pull but missed its frozen amplitude by about 4.4%. The passive-response correction was post hoc there. GC96 and [GC123](results/EX-GC123/EX-GC123_note.md) subsequently tested forecasts using that distinction. The defects and knots were supplied. [GC96](results/EX-GC96/EX-GC96_note.md) found the gap between active sourcing and passive response shrinking approximately as spacing to power 2.1–2.2. The pair-force ratio matched within 0.017%. GC123's two absolute ratios were 0.99765 and 0.99977. These are benchmarks for any emergent excitation.
- **GC97–101 and GC128.** A binding interaction must count its proper densities. [GC97](results/EX-GC97/EX-GC97_note.md) exposed the one-tick contact error. GC100 verified the three-site power or covariant weighting in two spatial dimensions. [GC101](results/EX-GC101/EX-GC101_note.md) ruled out the literal squared lapse weight for the tested flux. GC128 derives the weighting given proper-volume counting and universal proper rules, and explicitly restricts the simplex rule to labelled lattices.
- **GC103–119 and GC124–126.** The Hodge tensor problem in GC114–115 motivated the spinor coupling. [GC118](results/EX-GC118/EX-GC118_note.md) passed the ghost test in the stated frequency window. [GC119](results/EX-GC119/EX-GC119_note.md) reported 0.2500 for the normalized tensor-to-lapse ratio with its M4ln spectrum. This uses a different normalization from the clock-to-wave ratio below. GC124 tracked suppression of the raw mass artifact. GC125–126 addressed the vertex periodicity and spectral checks. The PI accepted the below-threshold ghost-free reading at GC126 closure on 8 December 2026. The heavy-mass resolution caveat remains. These tests do not prove positivity of all regulator states.
- **GC119–122.** [GC120](results/EX-GC120/EX-GC120_note.md) compared entanglement per area with independently inferred gravitational normalization. Agreement depended on spectrum and spacing. The differences were +3.7% and −1.6% for two spectra. Two M6 forecasts missed. GC121 showed why a constant per event drops out at fixed count. [GC122 Stage 2](results/EX-GC122/stage2/EX-GC122_stage2_note.md) explored fluctuating triangulations, with failed additivity and sampler checks among its limitations. Its B3 deficit-slope ratio was 1.01 ± 0.27 despite a 5.7-fold change in effective G. That fixed-time ensemble did not impose the expected Hamiltonian constraint. Neither result derives an entropy-stationarity law.
- **GC124–131.** The tensor, regulator, spinor and frame investigations separated physical response from artifacts. GC126 corrected a periodicity problem. GC127's static solution was already understood as a saddle. [Stage 1](results/EX-GC127/EX-GC127_note.md) passed with γ = 1.007 and clock-to-tensor ratio 0.9956. The first Stage 2 failed. [Stage 2c](results/EX-GC127/stage2c/EX-GC127_stage2c_note.md) separately passed with shear cost at most 0.16% of tensor cost using the Hodge version. GC128 made explicit the proper-volume and local-rule assumptions behind counting. GC129 missed three initial checks that GC134 traced to grid resolution. GC130–131 examined independent connection and frame changes, including a finite-spacing preference for frame twisting.
- **GC132–135.** Construction A results include a small clock time stiffness, a residual in the shift sector and growing constraint modes. GC134's refined clock-to-wave coupling ratio was 0.996, although its separate C6 check failed. GC135 continued the Euclidean response to real frequency. At the tested mass scale the tensor speed was about 1.0007 in light-speed units, the radiative-to-static coupling ratio 1.026, and the constraint-sector growth rate about 0.18 times the light-speed frequency. GC132's low-frequency calculation reduced the growth factor from 0.18 to 0.09 and the coordinate residual from 2.4% to 0.54% when the spectrum scale halved. GC135 did not run the half-scale comparison at the mass scale. Tensor agreement and the growth problem coexist. GC133 also supplied early random-substrate controls. See [paper §§4–6](https://github.com/RichardBenear/cvm-induced-gravity/blob/main/paper/main.tex#L398-L523) and [archived checks](https://github.com/RichardBenear/cvm-induced-gravity/blob/main/reproduce/check_extension.py).

### Random events and vacuum composition · GC136–146

- **GC136–141.** Several random constructions showed no extensive uniform shape term within precision. [GC137A](results/EX-GC137/EX-GC137_note.md) measured a central estimate 0.4% of the labelled-grid term, consistent with zero. GC138 failed its common-action test. Exact geodesics improved the coordinate control in GC139. [GC140](results/EX-GC140/EX-GC140_note.md) supported a common action in 2+1 dimensions and passed all three forecasts while failing both construction-quality gates. GC141's four-dimensional result concerns coordinate equivalence. The [GC141 plan](spec/EX-GC141_plan.md) explicitly distinguishes this from computing dynamics or Newton's constant.
- **GC142–143.** The photon had already been included in a lapse-stiffness calculation. GC142's rule G gave a photon contribution about −24.6% of the Dirac–Kähler value. P22's roughly 45% reduction involved different matter, regulators and geometric channels. GC143 tested dispersion and anisotropy on random events, with a narrow F5 miss.
- **GC144–146.** At fixed event count a constant per-event action drops out of variations. Arrangement-dependent fluctuations remain. The observed square-root scaling did not solve the amplitude problem. The tested four-dimensional amplitude was roughly two orders of magnitude above the paper's cosmological target. GC145 missed its box check. GC146 was aborted before production. See [paper §§7–8](https://github.com/RichardBenear/cvm-induced-gravity/blob/main/paper/main.tex#L524-L600) and the [exploratory log](archive/explore_LOG_to_2026-12-21.md).

### Scale and convergence · GC147–158

The [GC147 campaign](spec/EX-GC147_plan.md) proposed a shared random-substrate test of dynamics, gravity and sources. It stopped after Stage 1. Do not assume that the later proposed stages ran.

| Studies | Reading that should guide the next decision |
|---|---|
| GC147–148 | The tensor response in boxes 8 and 12 had the opposite sign to the forecast Einstein estimate. GC148 was separate. Later GC152–153 work identified strong contamination by a term odd in mass in the earlier comparison. The registered stop and misses stand. |
| GC149–153 | Spacing out the points changed the sign, but fixed spacing could introduce a uniform shape cost. Pairing opposite regulator masses greatly reduced the random-versus-spread difference. A sign change alone did not establish the desired limit. |
| GC154 | At box 8 and mass scale 1 the continuum response was about +0.352, the Einstein estimate −1.198 and the paired lattice result about +2.05. The continuum and lattice agreed in sign but differed by a factor of about 5.8. This later calculation changes the interpretation, not the forecast score. |
| GC155–158 | On B, GC155 A1 passed (+2.194 regular vs +2.059 Poisson in the tested comparison). This does not prove general independence of the point set. GC156 missed its original extrapolation. GC157 Q1 and Q3 passed, with fine errors around 0.4–0.5% of the Einstein reference. Q2 missed the rate target. GC158 passed E1–E3. Both the fine lattice (−0.147) and continuum (−0.157) have the opposite sign to Einstein in that thin box. |

Use the individual notes for [GC147 Stage 1](results/EX-GC147/EX-GC147_stage1_note.md), [GC151](results/EX-GC151/EX-GC151_note.md), [GC153](results/EX-GC153/EX-GC153_note.md), [GC156](results/EX-GC156/EX-GC156_note.md) and [GC157](results/EX-GC157/EX-GC157_note.md). The sign conventions for the finite-box response difference and the P22 action Hessian are distinct.

### What GC159 added

The [GC159 index](results/EX-GC159/README.md) links the analytical screens and numerical follow-ups. Its opening authorization note describes the initial analytical phase. The [log](archive/explore_LOG_to_2026-12-21.md) records later budgets separately.

| Work | Contribution and boundary |
|---|---|
| Entanglement and stress screens | Matched-stress preparations and moving cuts test what geometry can detect. The [normalization comparison](results/EX-GC159/entropy_curvature_normalization.md) is conditional on the source and shared mode. Entanglement entropy and configuration counts remain separate. No microscopic rule forces their balance. |
| P1–P6 | Identified the coordinate-dependent relaxation update and a large common response to uniform and nonuniform shear. [P2d](results/EX-GC159/P2d/README.md) used 23 point sets and could not resolve a persistent bulk term. P2d–P5 used positive masses with signed weights. [GC163B](results/EX-GC163B/README.md) confirmed that the odd-in-mass term dominated the relaxed sample spread for uniform shear at L4. Larger boxes and ripple comparisons require their own controls. Cancellation in a difference does not explain why the model selects it. |
| P7–P14 | Separate toy models tested equal-event matter operators, transport, connection relaxation and feedback. Smooth examples coexist with counterexamples. No universal effective metric or intrinsic lower bound on concentration was established. |
| P15–P18 | Primarily construction A. Reconnected the construction to the earlier vacuum. The static branch required fixed mean shape and a signed external source. [P18](results/EX-GC159/P18/README.md) found that the tested internal stresses could not replace the missing support. |
| P19–P21 | **No spontaneous gap was shown in the signed CVM vacuum.** P19 supplied a potential and Wilson probe. P20 used an added attraction and an unsigned flat, spin-free Whitney determinant for its 0.716916 threshold. P21 found attractive exchange in a restricted positive sector of A. The full saddle does not define that fluctuation measure. |
| P22–P24 | Overlaps GC142 in part and GC132/135 substantially. The later metric tests use full-scale A with a photon extension. P24's operator probe is distinct from an integrated residual. Added a combined determinant, unequal space/time tests and an [equal-eigenvalue fermion diagnostic](results/EX-GC159/P24/README.md). In the latter the residual fell rapidly when internal and external momenta decreased together. It persisted for fixed internal momenta. This is a regular-grid result. |
| P25 | A proper-density contact can be local. The signed common scaling fails. A flat comparison with fixed squared offsets permits a gap, but its critical coupling is about 36.5 in P20 units (lower bound 34.36, [independent estimate](review/EX-GC159-P25_claude_check.py)). The Wilson operator requires a separate test. |
| [P26](results/EX-GC159/P26/README.md) | The GC130 axial vertex gives attractive scalar exchange. In the local matched continuum test the feedback is 1/8 for four tastes and 1/2 in a one-species control. B has no independent torsion integration. Neither ratio measures its Wilson response. |

### Mass and microscopic geometry · GC160–162

- **[GC160 and addendum 1](results/EX-GC160/EX-GC160_note.md) · Torsion remains a paused candidate.** All four registered forecasts passed. Construction A showed no light propagating torsion mode below the tested threshold. Stiffness varied enough with momentum that P26’s constant-stiffness estimate alone cannot settle mass generation. The corrected feedback of 0.2425 for four transverse terms tests a constant trial mass at zero external momentum. It does not measure the onset of spontaneous mass. The original exclusion was withdrawn. The small negative stiffness at the lattice corner shrank with refinement, consistent with a discretization artifact.
- **[GC161](results/EX-GC161/README.md) · A single frame cannot fix Newton’s constant.** The GC08 lift rule supplies a candidate microscopic degree of freedom. Ordinary bosonic fluctuations fail the first supertrace cancellation needed in the proposed continuum construction. A physical cutoff is a separate possibility. The single-site spectrum leaves the collective statistics and coupling to slow deformation undetermined.
- **[GC162](results/EX-GC162/README.md) · Reuse the existing geometry.** The Delaunay–Voronoi construction already permits point displacement, changes in neighbours and spin transport. A shape tensor measures deformation. Assigning axes to it can introduce apparent rotation. Counting events and numerically relaxing points supply no physical law of motion.

### What the grain tests resolved · GC163A–E

Three measurements answer different questions. [GC141](results/EX-GC141/EX-GC141_note.md) changed coordinates while preserving physical geometry. [GC137](results/EX-GC137/EX-GC137_note.md) changed the shape of a flat periodic box and estimated how much of the response grew with volume. GC163 measured cell deformation and the vacuum response to small uniform shear. A finite box can respond to a change in shape even in the continuum.

| Evidence | What it establishes | Limit |
|---|---|---|
| [GC137](results/EX-GC137/EX-GC137_note.md) · four-dimensional random spinors | The fitted volume coefficient was (3.2 ± 7.5) × 10⁻⁵, consistent with zero. Its central value was 0.4% of the labelled grid’s coefficient. | The fit used L4 and L5, finite strain ±0.3 and an earlier regulator spectrum. It supports suppression within precision. Exact cancellation in the paired large-box limit remains unproved. |
| [GC163A](results/EX-GC163A/README.md) and [GC163D](results/EX-GC163D/README.md) · cell shape | Individual cells changed shape. The mean signed shear response was consistent with zero for fixed Poisson and readjusted points. Points relaxed once and then frozen retained a response near +0.037 at both L4 and L6. | Persistent shape memory did not predict the sign of the change in vacuum response. |
| [GC163B](results/EX-GC163B/README.md) · regulator control | Averaging opposite mass signs reduced the standard deviation across six relaxed L4 samples by 97.1%. | This measures variation between samples. It does not quantify stochastic probe error or establish that all lattice artifacts cancel. |
| [GC163C](results/EX-GC163C/README.md), [addendum](results/EX-GC163C/ADDENDUM.md) and [GC163D](results/EX-GC163D/README.md) · preparation | Readjustment lowered the paired response at both sizes. The difference between frozen pre-relaxed points and fixed Poisson points reversed sign. | Two sizes cannot establish whether either difference survives per unit volume in a large box. |
| [GC163E](results/EX-GC163E/README.md) · regular controls | A regular grid reproduced the L4 to L6 sign reversal in excess over the continuum. At coarse spacing the two regular grids approached different excess densities, about −1.21 and −1.41 × 10⁻⁴. At fixed physical box size both came within 4% of the continuum on the finest grid tested. | The reversal requires no randomness. The regular-grid plateaus cannot be assigned to the random substrate. Uniform shear alone cannot determine Newton’s constant. |

**Decision.** Retain intrinsic Poisson–Delaunay geometry as a supported construction. The evidence does not establish that cell motion generates gravity. GC163F would refine GC137 using paired masses, small strains and L8/L12 boxes. Its [deferral](RESEARCH_ROADMAP.md) preserves that distinction.

## Assumptions to carry forward

The [paper's assumptions](https://github.com/RichardBenear/cvm-induced-gravity/blob/main/paper/main.tex#L654-L674) are construction-specific. Record the following with each proposed comparison.

- One event counts one unit of proper four-volume. Equal local rules in proper units and a choice of quantum matter are inputs.
- Static knots, lattice spinors, Hodge forms and the added Maxwell field are different matter choices. Regulator partners are mathematical controls. The knot energy conversion sets the coupling in knot units.
- State the measure and subtraction. Regular-lattice local normal ordering removes a uniform term. Intrinsic random studies also examined raw costs. Later paired differences define additional observables.
- Specify dimension, spacing, box size, masses, wavelength and whether the source is imposed or generated. Euclidean response, continuation to real frequency and direct time evolution support different conclusions.
- Follow the [research protocol](RESEARCH_PROTOCOL.md). Exploratory results guide choices. A PI-closed investigation may contain failed forecasts. Preserve those verdicts and distinguish later interpretations.

## Open questions in priority order

1. **Origin of mass.** [P25](results/EX-GC159/P25/README.md) gives a criterion for B, including the distinction between the paired Wilson determinant and its positive squared-operator control. Identify a microscopic symmetry and source of attraction before treating that criterion as a physical mechanism. No archived result reviewed here combines B with the P20–P21 mechanism.
2. **Sourcing and dynamics.** Test whether the same constraints support the exterior response and remove growing modes. GC122, GC127 and P17 identify related issues in different settings. A half-scale GC135 continuation tests a finite-spacing hypothesis in A. B needs a feasibility study for time evolution. Neither test alone proves both outcomes.
3. **Microscopic rule for geometry.** What determines the point distribution and connectivity? [GC128](results/EX-GC128/EX-GC128_note.md) relates event counts to proper volume. GC161–163 leave the microscopic selection rule open.
4. **Entropy.** Return to fixed-volume stationarity only with an independent microscopic rule and the original criteria. Keep configuration counts separate from entanglement entropy.

**Other deferred work.** Quantitative comparisons of P23/P24 with GC132 require matched observables and scales. The post-GC145 work also remains outside paper v3.4.


### Source boundary

This is a question-level map, not an independent replication or a row-by-row verdict ledger. It combines the [history through GC121 and early GC122](paper/Exploration_History_v0.8.md), [paper v3.4](https://github.com/RichardBenear/cvm-induced-gravity), later research notes, [handoff](archive/HANDOFF_to_2026-12-21.md) and [archived log](archive/explore_LOG_to_2026-12-21.md). For GC161–163 use the linked reports and catalog directly. [Paper v3.4](https://doi.org/10.5281/zenodo.24909221) does not cover GC147–163. Its flat four-dimensional comparison concerns GC137A. When summaries disagree, retain the original scored outcome and record any later correction separately.

## 2026-12-23 addendum — regulator-free ring and geometric scalar

- [GC169](results/EX-GC169/EX-GC169_note.md): binding energy weighed correctly under the specified count rule to about 0.3%, but the localized bag survived only in a narrow regulator-dependent window. This does not measure independent inertial motion.
- [GC170](results/EX-GC170/EX-GC170_D0_note.md) removed the regulators: a stable massive twist persisted, but binding disappeared. [GC171](results/EX-GC171/EX-GC171_note.md) recovered the spinorial half-turn under consistent, supplied frame transport, not a spontaneously generated cycle.
- [GC172](results/EX-GC172/EX-GC172_note.md): complementary ring mass moments cancel and strongly suppress the measured uniform response, but the same DK-response operator with opposite determinant weight gives a negative lapse stiffness.
- [GC173](results/EX-GC173/EX-GC173_note.md): wide continuum limit has the Einstein sign at large wavelength; actual lattice integral not computed. PI closed the wide-box line; don't reopen it without a new reason.
- [GC174](results/EX-GC174/EX-GC174_note.md) (exploratory desk derivation, PI closure pending): a positive internal scalar Hessian follows from a candidate complementary squared-length mismatch with hardening quartic term. In the smooth proper-time reference minimally coupled scalars and true spinors reinforce the induced curvature coefficient. But one real scalar branch cannot cancel four Dirac determinant components; about 75% of the leading flat reference term survives. Four branches are a diagnostic only. Curved finite-grain response, physical multiplicity and light cone, nonlinear breather and particle binding are open. Do not count the continuum benchmark as a lattice gravity result, or the assumed length rule as the derived microscopic law.

- [GC174B](results/EX-GC174/EX-GC174B_note.md): five fractional volumes from an interior 4-simplex subdivision with a fixed sum supply four local frame-invariant coordinates, conditional on actual physical internal dynamics. The shared-face permutation connection gives a one-mode sign flip at odd-valence hinges; 52.3% of GC170's archived flat hinges have odd valence. Thus the natural transport is not four globally trivial scalar modes.
- [GC174C](results/EX-GC174/EX-GC174C_note.md): a squared combined external–internal symmetric strain produces t W L_j, and matches the actual flat angular GC171 Wilson-ring squared spectrum at equal twists to roundoff. Opposite twists preserve power moments below ring length at fixed external momentum, but the finite determinant differs. Assumed common W,t and trivial extra link transport; no real quantum multiplet, integrated vacuum cancellation or finite-grain G demonstrated.

**Current priority:** Resolve B's physical internal transport and C's common microscopic strain derivation before D/E. Do not tune scalar/fermion multiplicity or masses to obtain attractive gravity. See [Claude's review](review/EX-GC174_claude_review.md) and [response](review/EX-GC174_response.md). No new wide-box, random shear or full breather production run at this stage.

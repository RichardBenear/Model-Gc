# CVM research status and open questions

**Draft 0.1 for Richard Benear and Claude to review · 21 December 2026**  
Prepared by ChatGPT / Codex. Scope is GC01–GC159 through P24, grouped by research question. This is a synthesis of archived work. No new simulations, changed scores, study closures or run approvals.

## The decision this history supports

**Retain the four-dimensional exact-geodesic random construction as the reference for coordinate freedom.** Use the regular lattice for controlled comparisons and access to its existing dynamical calculations. To justify repeating the flat moving-cell test, identify a specific question that GC141 and GC159-P2a did not answer.

The leading open question for this investigation is whether one set of microscopic rules can produce a localized massive excitation, its inertia and its gravitational response. No single construction below demonstrates all three together with stable gravitational dynamics. In particular, a clock derivative measures how a prescribed geometry affects an excitation. To establish gravitational sourcing we also need the geometry produced by that excitation.

### Where to look before proposing another run

| If the proposal is to… | Read first | What would add information? |
|---|---|---|
| Let cell shapes and clocks adjust | [GC127](spec/EX-GC127_plan.md), [GC134](results/EX-GC134/EX-GC134_note.md), [P17](results/EX-GC159/P17/README.md) | Derive the missing mean-shape condition or support a localized source without external balancing forces. |
| Move points while preserving the same physical geometry | [GC141 driver](src/exgc141_run.py), [paired relaxation](results/EX-GC159/paired_relaxation.md) | Test a genuinely new update or a curved background with an independently checked physical observable. |
| Add the photon vacuum | [GC142](results/EX-GC142/EX-GC142_note.md), [P22](results/EX-GC159/P22/README.md) | Establish a common field content, regulator and observable before comparing magnitudes. |
| Determine whether the clock is a constraint | [GC132](results/EX-GC132/EX-GC132_note.md), [GC135](results/EX-GC135/EX-GC135_note.md), [P23](results/EX-GC159/P23/README.md) | Directly test the constraint and physical modes on the intrinsic random construction. |
| Recover the Einstein coefficient | [GC154](results/EX-GC154/EX-GC154_note.md), [GC158](results/EX-GC158/EX-GC158_note.md) | Separate approaching the finite-box continuum answer from reaching the long-wave, large-volume limit. |
| Generate mass from the vacuum | [P19](results/EX-GC159/P19/README.md), [P20](results/EX-GC159/P20/README.md), [P21](results/EX-GC159/P21/README.md) | Derive the interaction and its strength from the same rules used for the vacuum. |

## What moved in each construction?

1. **Regular cells with variable metric.** Connectivity stays fixed. The clock, proper link lengths, cell shape, frame and connection can change according to the study. GC127 freed the static scalar components at fixed proper volume. GC129 and GC134 tested nonlinear response. Calling this a rigid geometry would be misleading.
2. **Intrinsic random geometry.** GC139–141 used geodesic geometry to construct cells and spinor transport. GC141 compared the same physical sample in straight and wavy coordinates. It tested a transverse shift and a longitudinal re-spacing. The [archived residual](https://github.com/RichardBenear/cvm-induced-gravity/blob/main/data/metric/gc141_results.json) was about 0.000052 of the tensor response after regulator sums. This supports coordinate independence in the tested cases to integration accuracy. It does not demonstrate motion in physical time.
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

- **GC84–123.** The counted matter vacuum supplied a measurable response without an explicit bare gravity action in the induced calculations. In the [paper's static tests](https://github.com/RichardBenear/cvm-induced-gravity/blob/main/paper/main.tex#L246-L397), GC92 predicted planar interactions within 0.75% over tested cases. GC95 found roughly inverse-square pull but missed its frozen amplitude by about 4.4%. The passive-response correction was post hoc there. GC96 and [GC123](results/EX-GC123/EX-GC123_note.md) subsequently tested forecasts using that distinction. The defects and knots were supplied.
- **GC119–122.** [GC120](results/EX-GC120/EX-GC120_note.md) compared entanglement per area with independently inferred gravitational normalization. Agreement depended on spectrum and spacing. Two M6 forecasts missed. [GC122 Stage 2](results/EX-GC122/stage2/EX-GC122_stage2_note.md) explored fluctuating triangulations, with failed additivity and sampler checks among its limitations. Neither result derives an entropy-stationarity law.
- **GC124–131.** The tensor, regulator, spinor and frame investigations separated physical response from artifacts. GC126 corrected a periodicity problem. GC127's static solution was already understood as a saddle. Its first Stage 2 verdict remains failed. GC128 made explicit the proper-volume and local-rule assumptions behind counting. GC129 missed three initial checks. GC130–131 examined independent connection and frame changes, including a finite-spacing preference for frame twisting.
- **GC132–135.** Regular-grid results include a small clock time stiffness, a residual in the shift sector and growing constraint modes. GC134's refined clock-to-wave coupling ratio was 0.996, although its separate C6 check failed. GC135 continued the Euclidean response to real frequency. At the tested mass scale the tensor speed was about 1.0007 in light-speed units, the radiative-to-static coupling ratio 1.026, and the constraint-sector growth rate about 0.18 times the light-speed frequency. Tensor agreement and the growth problem coexist. GC133 also supplied early random-substrate controls. See [paper §§4–6](https://github.com/RichardBenear/cvm-induced-gravity/blob/main/paper/main.tex#L398-L523) and [archived checks](https://github.com/RichardBenear/cvm-induced-gravity/blob/main/reproduce/check_extension.py).

### Random events and vacuum composition · GC136–146

- **GC136–141.** Several random constructions showed no extensive uniform shape term within precision. GC138 failed its common-action test. Exact geodesics improved the coordinate control in GC139. [GC140](results/EX-GC140/EX-GC140_note.md) supported a common action in 2+1 dimensions but failed both numerical gates. GC141's four-dimensional result concerns coordinate equivalence. The [GC141 plan](spec/EX-GC141_plan.md) explicitly distinguishes this from computing dynamics or Newton's constant.
- **GC142–143.** The photon had already been included in a lapse-stiffness calculation. GC142's rule G gave a photon contribution about −24.6% of the Dirac–Kähler value. P22's roughly 45% reduction involved different matter, regulators and geometric channels. GC143 tested dispersion and anisotropy on random events, with a narrow F5 miss.
- **GC144–146.** At fixed event count a constant per-event action drops out of variations. Arrangement-dependent fluctuations remain. The observed square-root scaling did not solve the amplitude problem. The tested four-dimensional amplitude was roughly two orders of magnitude above the paper's cosmological target. GC145 missed its box check. GC146 was aborted before production. See [paper §§7–8](https://github.com/RichardBenear/cvm-induced-gravity/blob/main/paper/main.tex#L524-L600) and the [exploratory log](explore/LOG.md).

### Scale and convergence · GC147–158

The [GC147 campaign](spec/EX-GC147_plan.md) proposed a shared random-substrate test of dynamics, gravity and sources. It stopped after Stage 1. Do not assume that the later proposed stages ran.

| Studies | Reading that should guide the next decision |
|---|---|
| GC147–148 | The tensor response in boxes 8 and 12 had the opposite sign to the forecast Einstein estimate. The registered stop and misses stand. |
| GC149–153 | Spacing out the points changed the sign, but fixed spacing could introduce a uniform shape cost. Pairing opposite regulator masses greatly reduced the random-versus-spread difference. A sign change alone did not establish the desired limit. |
| GC154 | At box 8 and mass scale 1 the continuum response was about +0.352, the Einstein estimate −1.198 and the paired lattice result about +2.05. The continuum and lattice agreed in sign but differed by a factor of about 5.8. This later calculation changes the interpretation, not the forecast score. |
| GC155–158 | Regular-grid refinement isolated spacing effects. GC156 missed its original extrapolation criterion and GC157 missed its rate test. GC158 passed E1–E3 with a fine-grid coefficient −0.147 versus continuum −0.157 in Einstein units. Its finite transverse box was still far from the large-volume Einstein limit. |

Use the individual notes for [GC147 Stage 1](results/EX-GC147/EX-GC147_stage1_note.md), [GC151](results/EX-GC151/EX-GC151_note.md), [GC153](results/EX-GC153/EX-GC153_note.md), [GC156](results/EX-GC156/EX-GC156_note.md) and [GC157](results/EX-GC157/EX-GC157_note.md). The sign conventions for the finite-box response difference and the P22 action Hessian are distinct.

### What GC159 added

The [GC159 index](results/EX-GC159/README.md) links the analytical screens and numerical follow-ups. Its opening authorization note describes the initial analytical phase. The [log](explore/LOG.md) records later budgets separately.

| Work | Contribution and boundary |
|---|---|
| Entanglement and stress screens | Matched-stress preparations and moving cuts test what geometry can detect. The [normalization comparison](results/EX-GC159/entropy_curvature_normalization.md) is conditional on the source and shared mode. Entanglement entropy and configuration counts remain separate. No microscopic rule forces their balance. |
| P1–P6 | Identified the coordinate-dependent relaxation update and a large common response to uniform and nonuniform shear. [P2d](results/EX-GC159/P2d/README.md) used 23 point sets and could not resolve a persistent bulk term. Cancellation in a difference does not explain why the model selects it. |
| P7–P14 | Tested equal-event matter operators, transport, connection relaxation and feedback. Smooth examples coexist with counterexamples. No universal effective metric or intrinsic lower bound on concentration was established. |
| P15–P18 | Reconnected the construction to the earlier vacuum. The static branch required fixed mean shape and a signed external source. [P18](results/EX-GC159/P18/README.md) found that the tested internal stresses could not replace the missing support. |
| P19–P21 | P19 supplied a symmetry-breaking potential. P20 obtained a gap above coupling 0.716916 for an added attraction in an unsigned Whitney model. The cutoff changed the threshold and the signed scaling control did not produce the gap. P21 found attractive exchange in a restricted positive sector. The complete static saddle does not define that fluctuation measure. |
| P22–P24 | Revisited established photon and constraint questions. Added a combined determinant, unequal space/time tests and an [equal-eigenvalue fermion diagnostic](results/EX-GC159/P24/README.md). In the latter the residual fell rapidly when internal and external momenta decreased together. It persisted for fixed internal momenta. This is a regular-grid result. |

## Assumptions to carry forward

The [paper's assumptions](https://github.com/RichardBenear/cvm-induced-gravity/blob/main/paper/main.tex#L654-L674) are construction-specific. Record the following with each proposed comparison.

- One event counts one unit of proper four-volume. Equal local rules in proper units and a choice of quantum matter are inputs.
- Static knots, lattice spinors, Hodge forms and the added Maxwell field are different matter choices. Regulator partners are mathematical controls. The knot energy conversion sets the coupling in knot units.
- State the measure and subtraction. Regular-lattice local normal ordering removes a uniform term. Intrinsic random studies also examined raw costs. Later paired differences define additional observables.
- Specify dimension, spacing, box size, masses, wavelength and whether the source is imposed or generated. Euclidean response, continuation to real frequency and direct time evolution support different conclusions.
- Follow the [research protocol](RESEARCH_PROTOCOL.md). Exploratory results guide choices. A PI-closed investigation may contain failed forecasts. Preserve those verdicts and distinguish later interpretations.

## Proposed priority and review questions

**First use the archive.** Identify which existing random-spinor records contain enough information to compare a physical deformation and a coordinate control on the same sample. Check whether the records include the matter operator, transport and response needed for a mass-generation calculation. Report the missing quantity before proposing new computation.

1. **Mass and inertia.** Can the intrinsic vacuum produce an excitation without a specified mass scale or an adjustable attraction? Compare its rest energy, kinetic response and clock response including binding energy.
2. **Gravitational sourcing.** Can that same excitation produce a stationary exterior response without a prescribed signed source or unexplained boundary force? Keep the mean-stress problem explicit.
3. **Dynamics.** Does the intrinsic geometry remove the growing constraint modes when computed directly? Coordinate equivalence alone cannot settle this. The source and wave sectors still need a shared normalization.
4. **Entropy.** Can an independently specified microscopic rule select fixed-volume stationarity without assuming entropy maximization, Einstein's equation or Newton's constant?

**Questions for Claude’s review.** Please identify corrections by section and study ID, with a record link. In particular, check which GC147 stages actually ran, whether any later study already combined intrinsic transport with the P20–P21 mass question, whether the wording on GC140–141 and GC158 stays within their evidence, and whether a prior result changes the proposed priority. Flag any result transferred between constructions without justification. Richard retains the decision on scope and closure.

### Source boundary

This is a question-level map, not an independent replication or a row-by-row verdict ledger. It combines the [history through GC121 and early GC122](paper/Exploration_History_v0.8.md), [paper v3.4](https://github.com/RichardBenear/cvm-induced-gravity), later research notes, [handoff](HANDOFF.md) and exploratory log through GC159-P24. When summaries disagree, retain the original scored outcome and record any later correction separately.

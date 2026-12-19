# EX-GC159 assumptions audit

CVM, our construction. EXPLORATORY, analytical phase, 0 compute core-hours.
Owner and analysis: ChatGPT / Codex. Closure: PI only.
Plan: [EX-GC159](../../spec/EX-GC159_plan.md).

## Finding

No microscopic rule has yet been specified that derives fixed-volume entanglement stationarity.
Jacobson's implication is conditional on stationarity and additional assumptions. GC120 supplies a
useful planar consistency check for a formal PV-weighted quantity, not a proof of stationarity or
a physical entropy for arbitrary regions. A rule that only counts configurations cannot establish
a quantum entanglement statement without a map to quantum states.

Status below describes what a future candidate must supply. 'May assume' means a declared modeling
input for exploration, not a result. A hypothesis under test remains forbidden as an input.
E = quantum entanglement entropy, C = configuration-count entropy, – = neither.

## A. Jacobson's argument

Source: [Jacobson, Entanglement Equilibrium and the Einstein Equation, v4](https://arxiv.org/abs/1505.04753),
especially sections II–IV and the discussion of nonconformal fields.

| Item | Kind | Status and justification |
|---|---|---|
| A1. Vacuum and reduced state | E | Open. Specify a quantum state and a region algebra or tensor factorization, including boundary/gauge degrees of freedom. A classical event graph alone is insufficient. |
| A2. Universal UV area density | E | Assumed in Jacobson's argument. Test a leading area term and its state/position independence in the proposed regime. GC120 is a planar, regulator-weighted check only. Do not set eta = 1/(4 G hbar) as an input. |
| A3. Fixed spatial ball volume | – | May define a comparison at fixed proper spatial volume. Demonstrate how to measure it from event relations. Fixed total four-volume or global event count does not fix the local spatial ball volume. |
| A4. Vacuum stationarity | E | Forbidden input. Jacobson hypothesizes stationarity under joint field/geometry variations at fixed volume. Derive or test whether independent dynamics selects it. |
| A5. Entanglement first law | E | Established first-order identity delta S = delta <K>, K = -ln rho_0 (dimensionless), for suitable perturbations of a fixed reference algebra/state. Applying the local ball modular Hamiltonian to the IR energy requires the conformal vacuum and appropriate geometry. Check the modular kernel rather than assuming it for arbitrary states. |
| A6. Small maximally symmetric reference ball | – | May use as a local reference for the comparison. Establish geodesic distance and ball boundaries independently. Curvature expansion is leading order in ball radius over curvature scale. |
| A7. Nonconformal fields | E | Open. Jacobson needs an additional conjecture about the scalar contribution to entropy variation. Massive CVM regulators are nonconformal. Derive/measure the correction or restrict the first check to a justified conformal sector. |
| A8. Local Lorentz symmetry | – | Open for full dynamics. The ball construction uses arbitrary local timelike directions. Restricted Euclidean relabelling checks (GC141) do not establish Lorentzian invariance or absence of a preferred frame. |
| A9. Scale separation | – | Required for the approximation: spacing << ball radius << curvature radius, with boundary/finite-size effects controlled. Check a window rather than assume it exists. |
| A10. Maximum versus stationary point | E | Open. First-order stationarity is necessary for a smooth interior maximum. It does not establish a maximum or dynamical attraction. Test allowed second variations and perturbation evolution separately. |
| A11. Stress conservation and all directions | – | Required to infer the covariant Einstein equation (with a cosmological integration term) from local energy constraints. Test stress conservation and all timelike directions. A single component in one frame is insufficient. |
| A12. Entropy split and reference | E | The UV area change and IR state change are a leading-order decomposition with a common reference and regulator. Specify what is held fixed and avoid double counting geometry-induced changes in the state. |
| A13. Background and boundary conditions | – | State the maximally symmetric reference, subtraction, volume convention and boundary terms. A reference cosmological term must be treated consistently. No field equation is used to generate the test geometry. |

## B. What GC119 and GC120 supply

Sources: [GC119](../EX-GC119/EX-GC119_note.md) and [GC120](../EX-GC120/EX-GC120_note.md).

| Item | Kind | Status and justification |
|---|---|---|
| B1. Free Gaussian fermions | E | Assumed for the entropy calculation. The Gaussian correlation matrix determines the reduced-state entropy for the specified subsystem. Interacting matter requires another calculation. |
| B2. Planar cut | E | Calculated for planar equal-time cuts, with finite-size and cut-parity checks. A curved ball and its fixed-volume derivative remain untested. |
| B3. PV spectrum and limit | E | Chosen regulator weights/masses and small mass in lattice units. M4ln and both approached the continuum comparison more closely than M6. STr m^4 ln m^2 and STr m^6 conditions are design choices. Do not infer a physical spectrum from these fits. |
| B4. Area/stiffness relation | E | GC120 compared PV-weighted planar entropy with GC119 stiffness on different discretizations. At mu=0.1 the M4ln and both designs differed from 1/(4G) by +3.7% and -1.6%; M6 missed by +12.8%. The registered failures remain. Agreement is a consistency check, not a derivation of geometry selection. |
| B5. Fixed geometry | – | Assumed. The background is prescribed. No update law for geometry or vacuum equilibration was derived. |
| B6. Static vacuum | E | Assumed equal-time Gaussian vacuum. No time-dependent relaxation or dynamical stability was established. |
| B7. Physical entropy | E | PV negative weights give a formal subtraction, not the von Neumann entropy of a positive density matrix. GC120 states that physical-only entropy is lattice dominated. Specify a physical state, subsystem and subtraction before comparing with Jacobson. |
| B8. Uniform response | – | GC119's initial identification of the uniform TT term with the cosmological term was withdrawn in its GC121 addendum. Separate volume/trace terms from shape terms; do not tune a TT residual and call it a cosmological constant. |
| B9. G and normalization | – | Infer a stiffness from an independently computed response with stated units. Check the regulator dependence and distinguish measured stiffness from the physical Newton constant. No G or eta may be supplied to the candidate rule. |

## C. Obligations for a candidate rule

No candidate rule has been selected in this audit. Each item is open until a rule supplies evidence.

| Item | Kind | Requirement |
|---|---|---|
| C1. State space | – | Define events, relations, allowed configurations and the equivalence under relabelling. State what constitutes matter and geometry. Specify whether causal order is primitive or reconstructed. |
| C2. Nonlocality | – | Specify which relations can change and with what amplitude or weight. Check signaling and preferred-frame effects. Nonlocal correlations alone do not imply signaling or stationarity. |
| C3. Quantum dynamics | E/C | Specify Hilbert space, state, evolution and subsystem algebra for E. Classical transition weights provide C only. Unitary evolution preserves global entropy and need not increase subsystem entropy. |
| C4. Fixed volume | – | Compare admissible configurations at equal local proper spatial volume, with the same reference and boundary conditions. Conditioning a diagnostic on volume is allowed. A rule that rewards entropy or enforces its extremum is forbidden. Test volume calibration independently. |
| C5. Geometry readout | – | Define distances, volume, boundary area and curvature from relations without using the Einstein equation. Check flat and curved reference geometries and coordinate relabellings. |
| C6. Constraint target | – | Compare after evolution with the local Einstein energy constraint G_ab u^a u^b = 8 pi G T_ab u^a u^b (with a consistent reference cosmological term). Obtain the normalization independently from the same model. This is a diagnostic only. Full Einstein dynamics requires further constraints and evolution checks. |
| C7. Selection and stability | E/C | Distinguish a stationary entropy functional, a stable state and actual relaxation. Specify perturbations and time or ensemble definition. Detailed balance for configuration weights alone proves none of the entanglement claims. |
| C8. Universality | – | Repeat at different centers, orientations, ball sizes and matter perturbations. A rule fitted to one ball or frame does not establish a covariant law. |

## D. Forbidden-input check

Audit every candidate's equations, weights, boundary conditions, initialization and analysis.
The following must be absent from the rule itself.

- [ ] Einstein equation or Hamiltonian/momentum constraints.
- [ ] Entropy maximisation, stationarity, or fixed-volume entropy variation as a rule.
- [ ] Penalties, multipliers, acceptance weights or selection of outputs that enforce either.
- [ ] A prescribed G, eta, or fitted normalization chosen to obtain the target.

The equations may appear in an independent scoring calculation. The boxes remain unchecked until a
candidate exists. Record any violation and stop that candidate's mechanism claim.

## E. Entropy bookkeeping

| Symbol | Kind | Definition | Use |
|---|---|---|---|
| S_ent(A) | E | -Tr rho_A ln rho_A for a positive normalized reduced state | Primary stationarity diagnostic |
| delta S_IR | E | First-order state variation at fixed reference geometry, delta <K> | Matter response, with modular assumptions checked |
| S_area | E | Leading area contribution eta A in the specified regulator scheme | Geometric response; eta must be independently measured |
| S_PV | E (formal) | Signed sum of field entropies with PV weights | GC120 comparison only; not a physical entropy by itself |
| S_count | C | ln number of configurations or histories in a specified macrostate | Optional statistical diagnostic |
| H_p | C | -sum p_i ln p_i for a specified classical probability distribution | Optional weighted count; not quantum entanglement |

No E–C equivalence is established. A proposed bridge must specify a quantum state and calculate
its reduced density matrix, or prove the correspondence for the stated class of states.

## Change log

- 2026-12-19: Claude created the skeleton.
- 2026-12-19: ChatGPT / Codex completed the analytical audit. Expanded conservation, reference,
  entropy positivity, geometry readout and stability obligations. Corrected the skeleton's
  implication that GC120 establishes a universal physical eta. No candidate rule or numerical run.

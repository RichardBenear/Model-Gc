# EX-GC159-A: analytical candidate — relational hopping

CVM, our construction. EXPLORATORY. Owner and analysis: ChatGPT / Codex.
PI authorized analytical work only, 2026-12-19. Compute cap 0 core-hours.
No numerical simulation or code was run. Closure remains with the PI.
[Plan and criteria](../../spec/EX-GC159_plan.md) · [Audit](assumptions_audit.md).

## Result first

A simple nonlocal hopping rule can correlate matter and a changing graph, but it does not generally
select a stationary entanglement entropy. At a symmetric point it gives a Bell state with maximal
two-site entropy for either graph. This is a trivial saturation of the two-site diagnostic, with no
demonstration of a local gravitational law. The candidate does not meet GC159's success criteria.

## Definition

Use four marked events 1, 2, 3, 4. A fixed backbone has edges 12, 23, 34. A two-state
connectivity variable g adds edge 14 in state s or edge 13 in state l. Both graphs have four
vertices and four edges. The shortest graph distance from 1 to 4 is d_s = 1 or d_l = 2,
respectively. The markings identify the matter endpoints; simultaneous relabelling changes no
prediction. These are graph distances, not reconstructed Lorentzian geodesic distances.
Equal vertex and edge counts are a toy constraint. They do not establish equal local proper
spatial volume, or four-volume.

Place a two-level excitation on the endpoints, restricted to one excitation. Let |1> and |4>
denote its location, and let Z distinguish them. Choose J(d) = J0/(1+d^2), J0 > 0.
This is a deliberately simple assumed distance law that permits hopping across nonedges.
The joint Hamiltonian is

    H = sum_g |g><g| tensor [Delta Z/2 - J(d_g) X_m]
        - Gamma X_g tensor I.

Here X_m exchanges the excitation, X_g flips the shortcut, Delta is an independently specified
endpoint energy difference, and Gamma >= 0 is a graph tunneling amplitude. Evolution is unitary
under H. No entropy, Einstein equation, G or eta enters H. The graph flip is an assumed update
law. Neither its form nor J(d) is derived from CVM. Ground-state selection below is a further
state-preparation assumption, not a consequence of unitary time evolution.

## Conditional entropy calculation

First hold g fixed (Gamma = 0). Write Q_g = sqrt(Delta^2 + 4 J(d_g)^2). The matter ground energy
is -Q_g/2. For Delta >= 0, the larger endpoint probability is p_g = (1 + Delta/Q_g)/2.
The reduced state at one endpoint has eigenvalues p_g and 1-p_g. Its entanglement is

    S_g = -p_g ln p_g - (1-p_g) ln(1-p_g).

For Delta > 0 and J > 0,

    dS/dJ = (2 Delta J / Q^3) ln[(Q+Delta)/(Q-Delta)] > 0.

Since J(1) = J0/2 > J(2) = J0/5, S_s > S_l. A permitted graph flip changes the conditional
entanglement, despite unchanged graph counts. This is a finite difference between conditional
states, not a derivative of a demonstrated fixed-proper-volume functional. A continuous
interpolation of d is not itself an allowed microscopic move.

At Delta = 0, both conditional ground states are (|1>+|4>)/sqrt(2), and S_s = S_l = ln 2.
That equality follows from endpoint symmetry. Changing Delta away from zero reduces the entropy.
It does not establish stationarity for all physical fixed-volume perturbations.

## Geometry feedback in the symmetric limit

For Delta = 0 the common bonding matter state factors out of the joint ground state. The remaining
two-state graph Hamiltonian has diagonal entries -J_s and -J_l and off-diagonal -Gamma.
For Gamma > 0 its ground energy and short-graph probability are

    E0 = -(J_s+J_l)/2 - sqrt(((J_s-J_l)/2)^2 + Gamma^2)
    P_s = (1 + (J_s-J_l)/sqrt((J_s-J_l)^2 + 4 Gamma^2))/2.

In the no-excitation sector the same flip rule gives P_s = 1/2 for Gamma > 0. Adding the
excitation therefore biases the connectivity toward the shorter path. The graph is responsive
under the assumed Hamiltonian and ground-state preparation. This is a preference between two
hand-chosen graphs, not curvature, an inverse-square force or an Einstein constraint.

The matter endpoint entropy remains ln 2 in this limit while the graph state changes.
For Delta != 0 the joint ground state generally correlates geometry with matter. A conditional
matter entropy and the entropy of a subsystem after tracing out the graph are different
quantities. A physical region algebra and a convention for assigning graph degrees of freedom
would be needed before applying Jacobson's test to the joint state.

## Stability and controls

The finite Hamiltonian is Hermitian and bounded below. Its ground state is stationary under
unitary evolution up to phase. This does not imply relaxation toward the ground state.
The spectral gap in the symmetric bonding block is
2 sqrt(((J_s-J_l)/2)^2 + Gamma^2); stability of a continuum gravitational sector is untested.
The conditional entropy has a maximum at Delta = 0 as a function of detuning, but the rule
does not enforce Delta = 0 for general matter perturbations.

With Gamma = 0 the graph is frozen. With equal J_s and J_l the graph can flip without sensing
matter. With J = 0 there is no endpoint entanglement. These controls distinguish responsiveness,
entanglement and stationarity. No configuration-count entropy is used.

## Criterion assessment

- Admissibility — the toy Hamiltonian contains none of the forbidden gravitational or entropy
  inputs. Ground-state preparation, distance law, graph choices and tunneling are assumptions.
- Stationarity — not established. Conditional entropy depends on the graph for nonzero detuning.
  The symmetric case is a trivial two-site maximum and does not test all admissible variations.
- Stability — only finite-system ground-state stationarity is established. No relaxation,
  gravitational stability or general entropy Hessian is established.
- Geometry response — a graph probability responds to a source in the symmetric example.
  Proper local volume, curvature, stress tensor and independent G are unavailable. The Einstein
  constraint is untestable here.
- Controls — analytical limits above; no numerical controls were run.
- Stop — stop the mechanism claim for this candidate. Its limited feedback does not establish
  Jacobson stationarity. Do not promote the candidate to a numerical run to resolve missing
  definitions.

## Next analytical question

What independently motivated event rule supplies local proper volumes, geometry and quantum
region states, and what selection principle follows from that rule? Develop a candidate only
if its geometry and entropy observables can be defined without the forbidden inputs. A broader
rule may succeed or fail; this example is no general impossibility theorem.

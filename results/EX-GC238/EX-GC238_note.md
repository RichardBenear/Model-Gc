# EX-GC238 — Can stationary action adjust the vacuum network?

2026-12-30 · ChatGPT/Codex · EXPLORATORY · [Plan 1d04349](../../spec/EX-GC238_plan.md) · [Primary measurements](scores.json) · [Exchange trajectories](exchange.json)

**Yes, conditional on giving the connections freedom to move.** In eight 256-site networks, a localized pulse redistributed interaction strength without adding sites, changing field norm or requiring dissipation. The source is the mismatch of fields across a contact. Pulses with equal total energy gave different responses. At launch the same action was indifferent between thousands of nearby and distant replacement choices. It supplies a backreaction, but does not select an extended local geometry on its own.

## What we changed

[GC237](../EX-GC237/EX-GC237_note.md) let the field evolve on fixed wiring and found that an inferred map did not predict probe timing shifts. Here we changed the actual couplings. GC32C, GC33A and GC186 warn that free minimization of positive contact costs can delete links or favor clusters even at fixed degree. GC159's relational hopping connected graph and state without selecting entropy equilibrium. GC188 showed that local flips can be blind to some sources. We therefore ask a narrower question about transient evolution around the GC237 networks. See the plan for the catalog check.

The classical field z has the GC217 detunings and nonlinearity. Each undirected link e has fractional strength change q and conjugate momentum p. With d the original mean degree, the Hamiltonian is

    H = sum_edges [(1+q_e) |z_i-z_j|² / d + (p_e² + K q_e²)/2]
        + sum_sites [epsilon_i (|z_i|²-1) + 4 (|z_i|²-1)²].

Use the stationary action integral of the canonical field term i(z* zdot − zdot* z)/2 summed over sites plus sum(p qdot) minus H, restricted to allowed coordinates. The field obeys i zdot = ∂H/∂z*. Links obey

    qdot = p
    pdot = -K q - P [ |z_i-z_j|² / d ].

P projects onto changes preserving either every site's incident weight sum (local) or only the sum over the network (total). For unsigned site-by-edge incidence B, the local projector is I − Bᵀ(BBᵀ)⁻¹B. The total projector subtracts the edge mean. Frozen controls keep q=p=0. The projection enforces simultaneous constraints and can couple distant links. Neither budget is derived from CVM event counting.

The field and links see the same interaction in H. The kinetic term, spring, budgets and initial wiring are model choices. We use unit inertia and K=1 with .25 and 4 as checks. A real-time stationary action need not minimize energy along a trajectory. The isolated system exchanges energy and can oscillate. No update rule tells it where the pulse is.

## A diagnostic at equal energy

Each graph uses the same central site a as GC237 and its nearest connected neighbor b. Compare the unperturbed aligned field with three initial changes. A one-radian phase rotation at a fixes the target energy for that graph (1.296–1.838 model units). Match this energy to within 1e-11 with opposite phase angles at a and b or opposite density increments around unit density. Total norm is 256 in all cases. We subtract the evolving aligned control because site detunings alone start motion.

For a single changed site the edge cost is constant on its star and zero elsewhere. It is exactly a row of B times a constant. The local projector annihilates it. A one-site excitation therefore produces **zero initial constrained force**, whatever its phase. Once the field spreads, individual contacts become distinguishable. Under the total budget even the initial star can weaken, compensated elsewhere.

| Median across eight graphs | Single phase | Opposite phases | Opposite densities |
|---|---:|---:|---:|
| Initial peak link acceleration, local | 0 | .03112 | .00372 |
| Initial peak link acceleration, total | .04027 | .07517 | .00789 |
| Peak fractional change at t=.35, local | .000150 | .001330 | .000853 |
| At t=1.5, local | .002188 | .012854 | .014338 |
| At t=3, local | .006337 | .016937 | .018234 |
| At t=1.5, total | .022491 | .034874 | .037027 |
| At t=1.5, frozen | 0 | 0 | 0 |

Peak means maximum absolute source-minus-control change over links at the stated time. Local peaks at 1.5 ranged from .00119–.00291, .00962–.01533 and .01211–.01573 respectively. The shared a–b link weakened for the two-site pulses at .35. At 1.5 the median local two-phase peak was .01521, .01285 and .00637 for K=.25, 1 and 4. The response magnitude depends on the supplied stiffness.

A separate infinitesimal field perturbation at a couples instantly to each neighbor through the corresponding off-diagonal matrix element. The relative norm of the change of this column is exactly the RMS change of incident q. At 1.5 the local medians were .087%, .222% and .270% respectively. This checks actual coupling to a probe, not propagation time, deflection or gravity.

## Can a contact move to a different neighbor?

For a degree-preserving switch remove a–b and u–v, then add a–u and b–v, with four distinct endpoints and absent replacement links. For initially unchanged u,v and deviations A=z_a−1 and C=z_b−1 the energy released at fixed field is

    H_old − H_new = −2 Re(A* C) / d.

Any one-site change is neutral. Opposite density changes favor breaking the shared link. Opposite phase angles below π/2 do too. Identical nonzero changes favor keeping it. An added constant in the energy has no effect. The gain is independent of the distance to u and v. This follows directly from the unweighted GC217 interaction.

We enumerated switches involving either launch site, counting both possible pairings and excluding repeated endpoints and duplicate edges. All graphs passed a three-edge connectivity check, so deleting any two edges preserves connectivity. For the single-site launch no switch lowered energy. For either matched two-site launch **3,469–3,937** switches per graph lowered it, all by removing a–b. Median best gains were .03275 for phase and .00392 for density. These are competing alternatives, not simultaneous releases.

### Additional exchange test logged at 3ed1cfd

To distinguish a static preference from motion we allowed a single exchange coordinate x at a time. Old links carry 1−x and new links x, preserving all degrees. Its unit-inertia kinetic energy is xdot²/2 with no spring. The field Laplacian interpolates linearly between the old and switched matrices. The force is minus the derivative of the field energy with respect to x, initially the gain above. Start at zero with zero velocity. Stop at return, completion or t=3. The two extreme replacement choices were selected using positions solely to test locality.

| Replacement pair | Median summed new lengths | Median fraction at t=3, phase | Density |
|---|---:|---:|---:|
| Shortest | 2.69 | 5.93% | 6.54% |
| Longest | 7.28 | 4.89% | 5.43% |

All 32 trajectories developed partial new connections. None completed a swap or returned to zero by t=3. The initial forces were identical for both distances on each graph. Later trajectories can differ as the surrounding fields evolve. This diagnostic supplies a candidate switch and inertia. It cannot say which candidates a free network would select, or whether new links persist.

## Decision

Keep the shared action as a conservative benchmark for adjustable couplings. The experiment isolates two obstacles to using it for gravity. The response distinguishes arrangements of energy even at fixed total energy, and unrestricted candidate links permit equally favorable long shortcuts. A viable physical interpretation would have to explain how locality and the source law arise. A finite pulse test does not settle universality after coarse graining. No static attraction, independent geometry or preferred topology is inferred.

## Reproduction

Run [python src/exgc238.py](../../src/exgc238.py) then [python src/exgc238_exchange.py](../../src/exgc238_exchange.py) from the root with NumPy, SciPy and NetworkX. The [GC236 generator](../../src/exgc236_controls.py) calls GC217. Seeds 0–7. Records use aligned, single, phase, density ordering. The main solver integrates all four together by fourth-order Runge–Kutta, step .01 to time 3. It records launch, .35, 1.5 and 3. Worst absolute total energy, norm and weight-budget errors were 1.17e-5, 1.50e-6 and 4.2e-15 respectively. Minimum sampled weight factor exceeded .857. On seed zero halving the step changed reported peak shifts by less than 1.7e-7. Backward integration recovered the initial variables within 1.53e-6.

The second solver independently rebuilt the switched matrices, verified the count of beneficial choices and initial gain, and used adaptive DOP853. Total energy and norm errors stayed below 1e-12. Combined simulation CPU time was about 48 seconds. This exploratory record awaits PI review.

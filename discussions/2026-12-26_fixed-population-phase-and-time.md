# If the vacuum has a fixed population, what changes when space expands?

26 December 2026 · Richard Benear and ChatGPT/Codex · Discussion following GC204–208

Richard asked whether a fixed population of unobservable constituents could give rise to a changing number of observable vacuum cells through changes in phase and correlation.

This is a summary of the discussion and its open questions. It continues the [common vacuum hypothesis](2026-12-26_common-vacuum-hypothesis.md) after the [GC204–208 review](../review/EX-GC204-208_codex_review.md). No experiment was authorized or scored here.

## What do we actually observe?

Richard put the central issue this way in the conversation.

> It's very possible that fundamental constituents of the vacuum are not observable. All we see is the observables.

We have been asking what tells the vacuum to add a cell. That question assumes that the objects we count in the model correspond one for one to fundamental constituents. An observer inside the model could measure a travel time, compare two clocks, or excite a mode. How could that observer tell whether a new constituent had appeared?

It helps to keep three counts separate.

| Count | What would change it? |
|---|---|
| Fundamental constituents | A microscopic creation or removal process |
| Points in a numerical mesh | A change in how finely we represent the same system |
| Effective cells or modes | A change in what can respond independently to a physical probe |

Richard favored exploring a fixed first count and a variable third count. A simple picture is twelve constituents organized into four groups of three or six groups of two. Calling these groups “cells” earns us nothing until a probe can distinguish four independent responses from six. A group of synchronized oscillators may still have internal motions that the probe is too slow to resolve.

This suggests a useful check. If we count modes below a specified frequency, we should report which modes moved across the threshold, what happened to the remaining modes, and which internal clock set the frequency scale. A count that changes only when the analyst moves the threshold would tell us little about expansion.

## Conservation and the cost of change

Richard’s discomfort with literal cell creation came from conservation. There is no automatic conservation law for the number of lattice sites. The questions are which quantities the dynamics conserves, where energy and information go, and whether the evolution can be reversed. A fixed number of constituents and a fixed space of possible quantum states are separate assumptions. Neither guarantees energy conservation on its own.

[GC199](../results/EX-GC199/EX-GC199_note.md) showed why this matters. Abrupt insertion disturbed the vacuum. Blending the new cell into nearby ones improved matter evolution under a prescribed expansion. [GC200](../results/EX-GC200/EX-GC200_note.md) still needed an imposed phase. [GC180 R0d](../results/EX-GC180/EX-GC180_R0d_note.md) had already found that allowing more elements did not by itself solve the sign problem. Foster and Jacobson encountered excessive energy injection in a particular [growing-lattice model](https://arxiv.org/abs/hep-th/0407019).

The alternatives discussed were changing cell dimensions, rewiring connections, varying coupling strengths or clock rates, making previously inaccessible modes available, and reorganizing quantum correlations. Each must pass the same operational test. If a signal takes twice as many simulation steps to cross the system but the observer’s clock also takes twice as many steps to tick, the observer measures no additional delay. We need rulers and clocks built from the same vacuum as the signal.

## Phase information that entropy misses

Richard connected the organization of the underlying states to phasing and, through phasing, to time. A two-state example shows why an entropy calculation can miss something important.

For two qubits consider

$$
|\psi(\phi)\rangle = (|00\rangle + e^{i\phi}|11\rangle)/\sqrt{2}.
$$

Each qubit alone has the same state at every phase. The entanglement entropy stays at one bit, while the correlation measured along a pair of fixed X axes is $\cos\phi$. At phases zero and π the joint outcomes switch from perfectly aligned to perfectly opposed. Neither observer can see the switch in their own local results.

This gives us a reason to retain phase-sensitive observables alongside entropy. It also gives us a warning. A change of phase convention can change a formula without changing any measurement. The model must supply a physical reference, such as interference between two paths around a loop. The phase of a state, a phase on a link, and the overall phase assigned to a history in GC200 play different roles.

A relative phase can serve as a clock. A deeper claim is that comparisons between subsystems establish elapsed time itself. Evolving every phase against a hidden master clock would still assume an ordering. What relations between events survive if we change the order in which the simulation updates them? [GC195](../results/EX-GC195/EX-GC195_note.md) and [GC198](../results/EX-GC198/EX-GC198_note.md) explain both the value and the limits of that requirement.

## Could something be near in the sub-vacuum and far in space?

Richard asked that we leave microscopic locality open. Two places far apart by ordinary light travel might be close in a deeper network. Extra physical dimensions are one possible picture. Additional internal state variables are another. Having many state variables alone does not supply a shorter path.

We distinguished three observations that might otherwise look similar.

1. Two distant systems show a correlation when their records are compared.
2. A repeating phase pattern appears to cross the system faster than a light pulse.
3. A sender chooses between two actions now, and a distant receiver can distinguish that choice from local data before the light pulse arrives.

Only the third establishes a usable faster-than-light channel relative to the measured light cone. [Ordinary entanglement alone](https://astro.pas.rochester.edu/~aquillen/phy265/lectures/QI_B.pdf#page=25) cannot do this. A proposed extra interaction changes the physical question. Which observables couple to it, and how soon can the receiver detect an intervention? [Work on propagation bounds](https://arxiv.org/abs/quant-ph/0603121) illustrates how an effective causal cone can arise from microscopic interactions. Its relationship to the speed of the model’s light would have to be demonstrated.

## What the research history already tells us

Richard pointed out that both assistants have repeatedly proposed work covered in earlier threads. Codex’s initial summary began at GC181 and missed several directly relevant investigations, including its own GC159 analysis. The earlier results change what a useful follow-up would ask.

| Earlier work | Constraint on this discussion |
|---|---|
| [GC32A](../results/EX-GC32A/EX-GC32A_note.md), [GC32B](../results/EX-GC32B/EX-GC32B_note.md), [GC32C](../results/EX-GC32C/EX-GC32C_note.md), [GC33A](../results/EX-GC33A/EX-GC33A_note.md) | A static vacuum state and its energy did not determine a common propagation cone. Geometry inferred from response was already investigated. The positive oscillator model favored clustering. GC33A also records Richard’s earlier graphity work and the limits of the available record. |
| [GC38A](../results/EX-GC38A/EX-GC38A_note.md), [GC38B](../results/EX-GC38B/EX-GC38B_note.md), [GC39A](../results/EX-GC39A/EX-GC39A_note.md) | The lattice area comparison worked well in GC38A. GC38B tested entanglement as a clock and recovered about 60% of the predicted response to changing the clock rate. GC39A found the wrong scaling for the proposed equilibrium mechanism. |
| [GC40A](../results/EX-GC40A/EX-GC40A_note.md), [GC40C](../results/EX-GC40C/EX-GC40C_note.md), [GC41](../results/EX-GC41/EX-GC41_note.md) | Fixed-volume rewiring, shared entanglement and signal delays were tested. A hub produced a local defect whose influence decayed too quickly for long-range gravity. |
| [GC120](../results/EX-GC120/EX-GC120_note.md), [GC181](../results/EX-GC181/EX-GC181_note.md)–[GC184](../results/EX-GC184/EX-GC184_note.md) | Two regulated designs in GC120 matched the entropy and stiffness estimates closely. The later random-network comparisons showed dependence on how the fields were coupled. |
| [GC159](../results/EX-GC159/README.md), especially [GC159-J](../results/EX-GC159/matched_stress_benchmark.md) | The project already pursued nonlocal rules for entanglement equilibrium. Two preparations with matched stress had the same first-order entropy response but could differ at second order. A new comparison must specify what is held fixed and to what order. |
| [GC186](../results/EX-GC186/EX-GC186_note.md)–[GC188](../results/EX-GC188/EX-GC188_note.md), [GC196](../results/EX-GC196/EX-GC196_note.md) | Counting, causal sets, phase–geometry exchange and stretching fixed links all have prior tests. In GC196 the response changed sign when the network was rebuilt instead of merely stretched. |

A useful continuity aid would be a map organized by physical question, with links to prior results, assumptions, and reasons to reopen each question. Richard also recalled earlier group-theoretic work. A missing catalog match should be recorded as a gap in retrieval, never taken as evidence that a proposal is new.

## A question worth carrying forward

**Can two preparations with the same microscopic population, energy and entropy across selected boundaries give different observable distances or clock readings because of a physically measurable phase difference?**

Before designing a run, compare this question with GC32B, GC38B, GC159-J, the internal-ring work and GC188. Identify what earlier tests already held fixed. Then ask whether one unchanged microscopic law admits both preparations with matched local stress and a common physical phase reference.

A difference in one probe could just be ordinary interference. A stronger result would be agreement between independent probes on a changed geometry, including clocks made from the system itself. To connect that result to apparent cell creation, we would still need to show that additional independent responses become accessible and explain where they came from. If only the phase pattern changes, we have learned something about correlations while the original question of expansion remains open.

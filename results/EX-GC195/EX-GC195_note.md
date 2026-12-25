# EX-GC195 — design note: when are two tick orders the same history?

2026-12-25 | Claude | EXPLORATORY (desk; no runs) | Go-ahead: "do both" (Richard, 2026-12-25 19:49 UTC) |
**PI CLOSED on merge of PR #260** (unless Richard writes "it's open"). CVM, our construction. Nothing here approves a run.

## Conclusion

1. **Tick order can be made irrelevant exactly, by definition.** Let a history be a set of events with their links, and let its weight depend
   on nothing else. The order in which the events were added is then bookkeeping.
2. **That alone is not gravity.** It gives neither the shift between tick orders that GR requires nor a rule for which histories
   dominate. EX-GC31A already has order-free rules without a common light cone.
3. **Our existing random networks obey the rule only in a trivial way.** They count time like space, so their events have no before and
   after. I overstated this when I suggested the idea in the thread. The missing step is to get from such a network to real time.
4. **The idea has a serious known obstacle.** If any pattern of before-and-after links is allowed, non-geometric histories outnumber
   smooth ones by far more than a matter vacuum can offset (EX-GC187). Counting tick orders makes this worse. The way out is a rule in
   which each event has only a few parents. That conflicts with exact Lorentz symmetry of a single random network.
5. **It removes one earlier objection.** Ordinary matter with no built-in slicing can give the scale of space a negative term. In 1+1
   dimensions this is a known exact result. So partner fields are not needed in principle.
6. **The first test should be in 1+1 dimensions**, where the exact answer is known: one ordinary field on a random network, target
   −1/(24π). A failure would stop this idea at its first step.

## 1. What counts as the same history

- **Event:** one elementary update, worth one unit of proper spacetime volume (EX-GC128).
- **History:** the events and their direct links, with matter labels, and without names for the events.
- **Stage:** the set of events that have happened so far. It must contain the parents of each of its events. Space at that stage is its newest layer.
- **Tick order (schedule):** an order for adding the events in which parents come first.
- **Same history:** two schedules that end with the same events, links and labels.

Any two schedules of one finite history are connected by swapping neighbouring, unlinked ticks. So a weight is independent of the order exactly
when each such swap leaves it unchanged. A weight written as a function of the finished history does this automatically.

**This must not identify too much.** Two histories in which a clock ticks a different number of times are different histories.

**One choice matters.** Either each history counts once, or each schedule counts once. In the second case a history is weighted by its number
of schedules. In the classical growth models of Rideout and Sorkin, the probability of a history is that number times a factor
which does not depend on the order. This note takes the first choice; section 4 gives a reason.

## 2. The shift: a readout, not an assumption

GR needs more than equal results. If each place advances by its own clock time, first N then M or first M then N, the same surface is
reached but the points are displaced by ξ^i = q^ij (N ∂_j M − M ∂_j N).

- To ask this of a history, "advance by a clock time" must be defined from the history itself. A natural choice is to advance each place by the
  longest chain of events from the current surface. The start of that chain labels the new point.
- In any history that looks like smooth spacetime, the displacement then follows from geometry. In an order-free history that does not, there is no
  reason for it to appear. That is how EX-GC31A and EX-GC194 fit together.
- So the shift tests whether a history is spacetime-like. It does not show why such histories should dominate.

Three separate things are needed: order-free weights, clocks that count events, and dominance of spacetime-like histories. We can write down the first two. The
third is the open dynamical problem.

## 3. How matter's phase is carried

- **A persistent particle** is a chain of linked events from the first surface to the last. Its amplitude is a sum over chains, with one factor per
  link and one per event visited. Johnston did this for scalar particles on causal sets and recovered the continuum propagator. The sum uses only
  the links, so it does not depend on the tick order.
- **Its phase follows the length of the chain**, which measures proper time.
- **A vacuum offset follows the total number of events** and drops out when that number is fixed (EX-GC121). So matter and vacuum energy
  are told apart, as EX-GC188 and EX-GC191 required.
- **Not solved: fermions on histories with a before and after.** Our spinor constructions live on networks that count time like space (EX-GC136, 137, 141).
  I did not find an established fermion rule for causal sets, but the search was short.
- **Not solved: the constraint.** Summing over histories with only forward time gives a propagator, not automatically a state that obeys the constraint
  (raised in the GC186–189 discussion). With a fixed total number of events, one global constant also stays free. Both must be
  handled explicitly before anyone claims a constraint.

## 4. Which histories win

- **All before-and-after patterns allowed.** Layered, non-geometric patterns number about exp(0.173 N²). EX-GC187 found the vacuum of one scalar
  separates layered from smooth patterns by only 0.001 to 0.0015 N², an amount that grows more slowly than N².
- **Counting schedules makes it worse.** The logarithm of the number of schedules is about N ln N for a two-layer pattern and about ½ N ln N for a
  random 1+1 spacetime. So schedule counting favours the layered pattern, though by far less than N².
  This follows from simple bounds. For two layers: at least 2 ln((N/2)!) and at most ln(N!). For the 1+1 case: the product of the layer factorials
  below, and (largest width)^N above, with about √N layers of about √N events.
- **A few parents per event.** If a rule attaches each new event to a bounded number of nearby events, the logarithm of the number of histories grows at
  most like N ln N, instead of N². A matter vacuum, which contributes about one term per event, could then matter.
- **The cost.** Bombelli, Henson and Sorkin proved that a Lorentz-invariant random scattering of points cannot be given a finite number of
  neighbours per point without breaking that invariance. A sum over many histories might restore the symmetry on average. I know of no proof either way.

**Design choice:** few parents per event, each history counted once, weight supplied by matter. This is close to the
causal rewriting rules of the parent programme, and to the locally causal engine we deferred. EX-GC191 showed that positive counting alone gives
matter the wrong sign there. The matter weight would have to supply the right one.

## 5. Why ordinary matter is not excluded

EX-GC180 R0 found that ordinary particles in smooth time with a fixed cutoff always give the scale a positive term. In 1+1 dimensions the exact answer for a
massless field that treats all slicings alike is different. For a metric stretched by e^{2φ}, apart from the volume term,

ln Z[φ] − ln Z[0] = (c/24π) ∫ (∂φ)², so the effective action is −(c/24π) ∫ (∂φ)².

Here c counts ordinary fields and is positive (c = 1 for one scalar). A normal field would have a positive sign. This is the negative sign of GR's scale term,
from ordinary matter with no partners. Published 2D quantum cosmology uses the same fact: a large positive c gives the scale the "wrong" sign.

- **Check of the sign.** The variation (c/24π) √g R, integrated over a sphere (∫√g R = 8π), gives ln Z = (c/3) ln(radius). That is the known result.
- **Limits.** Gravity in 1+1 dimensions has no forces or waves. In a full theory there, the relabelling freedom adds its own contribution of −26 to c.
  The example shows that the positivity argument can be avoided. It does not show that 3+1 dimensions work.
- **What is still puzzling.** EX-GC180 R0d found that adding cells never lowers the energy in real time. The two results must differ in how the
  cutoff follows the stretching. Finding that difference is the main purpose of tests A and B.

## 6. What would prove the idea wrong

| Gate | Question | The idea fails if | Cost |
|---|---|---|---|
| A. Scale sign | On a 1+1 random network rebuilt for each metric, does one ordinary scalar, with no partners, give −1/(24π) for a scale ripple? | the coefficient is zero or positive within errors, or does not settle as the network is refined | rough guess 0.5 to 3 core-h; benchmark first |
| B. Real time | Is the same averaged network a legitimate quantum theory when one direction becomes time (reflection positivity)? | reflected correlations have a negative part that survives averaging and refinement | small, same engine |
| C. Shift | On random 1+1 orders, do clocks made from the longest chains give the displacement in section 2? Does the EX-GC31A wiring fail to? | no agreement as density grows, or the control passes too | seconds to minutes |
| D. Which histories win | With few parents per event, do smooth histories dominate, and does matter make them contract? | non-geometric histories dominate, or matter has the wrong sign as in EX-GC191 | large; new engine and its own plan |

- **A and B matter most.** If A passes and B fails, the good sign exists only in imaginary time, and the EX-GC180 obstruction stands in real time. If both
  pass, that obstruction came from the fixed cutoff.
- **C is necessary but weak.** It should pass for any spacetime-like history.
- **D is the actual mechanism test.** I would not start it unless A, B and C pass.
- **Even if all four pass**, the size of G, 3+1 dimensions, fermions and the constraint remain open.

## 7. Suggested next step

Gate A, as its own study with frozen forecasts. The exact answer is known, so a pass confirms our construction and is not a discovery. I expect a
pass, because EX-GC141 found each field relabelling-invariant on its own. The main risk is noise. In EX-GC136 the single physical field was about nine times
noisier than the balanced set. A short benchmark should come first and set the cost.

## 8. Prior-work check

- **Question:** can order-independence be an identity of the event histories, and what must be added to make it gravity?
- **Searches run** (`tools/build_catalog.py --search`): causal set, partial order, linear extension, same history, causal invariance, label
  invariance, relabelling, event order, sprinkling, discrete covariance, proper time, phase history, sum over histories, Liouville, Polyakov, trace anomaly,
  conformal anomaly, central charge, reflection positivity. Also a text search of notes and plans.
- **Closest studies:** EX-GC31A and 35F (order-free wiring), 128 (one event per unit volume), 133, 136 and 141 (random networks), 187 (causal-set screen),
  190 (tent moves), 191 (counting sign), 194 (what the rule implies).
- **What is new:** the split into three separate requirements, the schedule-counting bound applied here, and gates A to C. EX-GC136 tested uniform shape changes with
  partners, and EX-GC140 tested scale ripples with partners in 2+1 dimensions. Neither tested one ordinary field alone.
- **Could existing data answer gate A?** No.
- **Class:** design.

## Sources

- Rideout and Sorkin, [A classical sequential growth dynamics for causal sets](https://arxiv.org/abs/gr-qc/9904062).
- Bombelli, Henson and Sorkin, [Discreteness without symmetry breaking: a theorem](https://arxiv.org/abs/gr-qc/0605006).
- Johnston, [Particle propagators on discrete spacetime](https://arxiv.org/abs/0806.3083).
- [Remarks on 2D quantum cosmology](https://arxiv.org/abs/2406.15271): sign of the scale mode for large c.
- The sphere formula and the 2D effective action are standard results quoted from memory; only the consistency check in section 5 was done here.

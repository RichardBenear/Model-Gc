# EX-GC193 — the ticking vacuum decays once particles interact

2026-12-25 | Claude | EXPLORATORY | Go-ahead: "go ahead" (Richard, 2026-12-25 19:03 UTC) |
**PI CLOSED on merge of PR #259** (unless Richard writes "it's open"). CVM, our construction.

- **Forecasts:** LOG row, commit 004e8997, before any run.
- **Code:** `src/exgc193.py`, `src/exgc193_recompute.py` (imports nothing from the first), `src/exgc193_posthoc.py`. Cloud, 4 cores.

## Conclusion

1. **The EX-GC192 lead fails the kill test.** Everywhere in the window where the tick-based walk has GR's sign pattern, a weak
   interaction makes the vacuum decay. It creates two particles and two holes at a time, at a rate of 2.3 to 6.6 times g²
   per cell per tick (g is the coupling strength).
2. **It is fast.** At g = 0.1 that is one event per cell every 15 to 45 ticks. To last 1e61 ticks (the age of the universe, if a
   tick is a Planck time) the coupling would have to be below about 1e-31.
3. **The good sign and the decay have the same cause.** Both need pairs above and below half the tick rate. In a single
   connected band of particles you cannot have one without opening the other. This is a paper argument, given below.
4. **Outside the window the two-pair decay is absent**, but there the sign is wrong.

Two of the five forecasts pass as registered. H3 failed because the decay is faster than I forecast. H4 and H5 failed because the
small-box tests were badly designed. The conclusion rests on H1, H2 and the paper argument.

## Paper argument

- Free quasi-energies are ±ω(k) with 0 < ω < π per tick. A pair at one momentum has energy 2ω and counts in the scale and shear
  inertia with the sign of cot ω: positive below ω = π/2 and negative above it.
- If all pairs are below π/2, the scale inertia is positive, which is the wrong sign. If all are above, the shear is negative
  too, so gravitational waves would be unhealthy. GR's pattern (scale negative, shear positive) therefore needs pairs on both sides.
- In one connected band, ω then passes through π/2 on some surface in momentum space. Take two pairs on that surface. Their
  momenta cancel and their energies add to 4 × π/2 = 2π, one full tick quantum, which counts as zero energy.
- So a two-particle, two-hole decay is always allowed by energy and momentum. It can only be prevented if the interaction
  has zero strength there. The numbers below show that it does not, for the two interactions tested.

## Scores against the frozen forecasts

| forecast | result | verdict |
|---|---|---|
| H1: at hop 0.40π (all pairs below half the tick rate) the rate is exactly zero | 0 for both interactions, 3 masses; largest ω is 0.491π, so the energy sum cannot be met | PASS |
| **H2 (main): nonzero rate at all 15 window points, both interactions** | 30 of 30, each more than 200 standard errors | PASS |
| H3: rate/g² between 1e-4 and 1 | 2.28 to 6.59: larger than forecast | FAIL |
| H4: exact box matches perturbation theory to 5% at g = 0.01, 60 ticks | 1 of 8 runs | FAIL |
| H5: late excitation in the window at least 5 times the hop 0.40π value, g = 0.3 | 0.1 to 2.6 times (D), 2.3 to 2.9 times (S) | FAIL |

D is an on-site charge interaction and S an on-site mass-density interaction. The rate falls steadily from hop 0.60π to 0.80π.

## The two small-box failures (post hoc)

- **H4.** At g = 0.01 and 60 ticks, the energy shifts from the interaction add up to a phase that is not small, and one box had already
  lost 72% of its vacuum. With g = 1e-4 all 8 runs agree with perturbation theory to 0.43%. The code and the theory agree;
  the registered coupling was too large for the comparison.
- **H5.** The control at hop 0.40π has its fastest pairs only 2% below half the tick rate, so g = 0.3 blurs the threshold.
  A box of 4 cells also has few states, so individual cases may miss the decay by luck.
- **Weaker coupling, g = 0.1, interaction S:** 0.01 to 0.08 excited particles per cell for hops 0.10–0.40π, against 0.96 to
  0.97 for 0.60–0.80π. A value of 1.0 is a fully scrambled (infinite temperature) state.
- **Interaction D is mixed in this small box.** At g = 0.1 it reaches 0.35 and 0.45 at hops 0.70π and 0.80π, but only 0.005
  at 0.60π, and one of the four boundary choices at 0.70π stays quiet. In the large-volume rate D is as strong as S.

## Checks

- **Rate.** Recomputed from explicit spinors with other random momenta and a different smoothing of the energy condition, at 10 of
  the 18 points. It agrees to within 3%. The difference is above the statistical error at hop 0.60π, near the threshold, so
  quote the rates to about 3%.
- **Box.** Six runs were repeated with explicit many-body matrices. They agree to at least 8 digits.

## Limits

- Two contact interactions, second order in g, one walk rule. An interaction that vanishes exactly on the ω = π/2 surface
  would escape; none is known here.
- Two particle types that never exchange energy (EX-GC192 F4) also escape the argument. Gravity itself couples
  to everything, so this looks unlikely, but it was not tested.
- Below half the tick rate, decays with more pairs become possible at higher order. They should be much slower and were not computed.
- The rate describes the start of the decay, not the end state in a large volume.
- **Cost about 0.2 core-h, over the own stop of 0.1** (within the 2 core-h cap). The post hoc scan was the largest part.

## What follows

- The search for a vacuum of ordinary particles that supplies GR's negative scale term has now failed in smooth time (EX-GC180 R0,
  R0d), by counting (EX-GC191) and in ticks (here).
- The remaining reading is that the negative sign is not a property of the vacuum's energy at all. In GR it is harmless because the
  scale is not an independent moving part; it is fixed by a constraint.
- The natural next question is whether a consistency rule, that neighbouring cells may tick in any order, forces that
  constraint and its sign. EX-GC34I/J/Z looked at parts of this and must be re-read first.

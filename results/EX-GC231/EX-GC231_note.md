# EX-GC231 (EXPLORATORY): real-time positivity does not fix the Wilson strength on the random network; the network itself nearly removes the time doubler

Model Gc / CVM work is our own construction. 2026-12-28 | Claude | Go-ahead: "go ahead" (Richard, 19:47 UTC; plan spec/EX-GC231_plan.md, cap 2 core-h) | about 0.3 core-h.
Closure: PI CLOSED on merge of PR #268, unless the PI says "it's open".

## Conclusion

1. **Option 1, fixing r by a physical criterion, does not work on the random network.**
   - On a regular lattice, single-step real-time positivity selects exactly r = 1 (site reflection positivity only at r = 1; hep-lat/9411012). Our control reproduces this.
   - On the random 4D network the same diagnostic has no minimum at r = 1. It is broad and shallow over r ≈ 0.5–0.9, at the floor set by the finite box, and it rises above r = 1.
   - So r is not fixed by the rule, and G stays regulator-dependent through r: κ = +0.083 at r = 0.5, +0.107 at r = 1.
   - Frozen F2 (one r\* in [0.8, 1.2]) **FAILED**, and Stage C was not run. This is the "no sharp selection" outcome I gave about 40%.
2. **Why, and the unexpected lead.** On a regular lattice the r < 1 signal is the time doubler, which is complete at r = 0: leakage W = 1.00. On the random network, the **naive fermion (r = 0) already has W = 0.067**, and W falls to the floor by r ≈ 0.5. The randomness of the network itself almost removes the time doubler that the Wilson term exists to remove. If the same holds for all 15 doublers, the regulator could be dropped (r → 0), which removes the knob by a different route. This is post hoc and needs its own test: a naive or weak-r fermion's induced κ and doubler count on the random network. There is older literature on random-lattice fermions and doubling (Christ–Friedberg–Lee) to check first.

## The frozen Stage B and its flaw (recorded, not smoothed over)
The frozen run used antiperiodic transverse boundaries, which have no zero-momentum mode, so "sum over the transverse slab" was not a zero-momentum projection. With nonzero transverse momentum, the wrong-direction correlator does not vanish at r = 1 even on a regular lattice. As frozen, B1, B2 and B3 all **FAILED** (W(1) = 0.46, decreasing monotonically up to r = 1.5), but the measure itself was wrong. I found this by running the regular-lattice control *after* the frozen run. It should have come first; that is the lesson.

**Amendment 1 (post hoc):** periodic transverse directions. Its regular-lattice control matches the exact finite-box formula to within 5–10% (the excess is from the 0.02 jitter):

| r | 0 | 0.1 | 0.25 | 0.5 | 0.75 | 0.9 | 1.0 | 1.1 | 1.25 | 1.5 |
|---|---|---|---|---|---|---|---|---|---|---|
| hypercubic exact, Lz 16 | 1.000 | 0.593 | 0.274 | 0.0696 | 0.0158 | 0.0071 | 0.0091 | 0.0086 | 0.0121 | 0.0240 |
| hypercubic control | | | | 0.0749 | 0.0170 | 0.0076 | 0.0097 | 0.0092 | 0.0130 | 0.0265 |
| random, network 0 | 0.067 | 0.039 | 0.021 | 0.0088 | 0.0112 | 0.0106 | 0.0152 | 0.0216 | 0.0334 | 0.0562 |
| random, network 1 | | | | 0.0103 | 0.0123 | 0.0105 | 0.0150 | 0.0217 | 0.0340 | 0.0573 |

W = Σ|G−| / Σ|G+| over separations 1.5–5 along the long axis, mass 0.6, box 4 × 4 × 16 × 4. In an infinite box the hypercubic W(1) is exactly 0; the floor near 0.007–0.009 is the wrap-around of the antiperiodic long axis.

## Limits
A random network has no time slices or reflection symmetry, so it has no exact transfer-matrix positivity to test, only this statistical wrong-direction leakage. A longer box would lower the floor, but it would not turn a broad minimum into a selection.

## Next (not run, not approved)
- **Lead from point 2:** measure the induced κ and an effective doubler count for the naive (r = 0) and weak-r fermion on the random network with the EX-GC229 engine (cheap, about 0.5 core-h), after a literature check on random-lattice doubling.
- Otherwise option 3: r-independent ratios, such as the light fermion's share of κ or species ratios at equal r.

Files: src/exgc231.py, results/EX-GC231/stageB.json (frozen, invalid measure), stageB_amended.json. Platform: Linux cloud, Python 3.13.18, numpy 2.5.3, scipy 1.18.1.

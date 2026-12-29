# EX-GC233 (EXPLORATORY): matched partners cancel the spurious band, but G's r-dependence sits in the curvature coupling, which the partners don't share

Model Gc / CVM work is our own construction. 2026-12-29 | Claude | Go-ahead: "go ahead with that plan" (Richard, 14:09 UTC) | about 0.32 core-h.
Closure: PI CLOSED on merge of PR #268, unless the PI says "it's open".

## Conclusion

1. **The construction works as designed.** The partners are the fermion's own operator with the spin connection switched off. They cancel the fermion exactly on flat networks and under a uniform shear (0 to machine precision), spurious Wilson band included. This is the Frolov–Fursaev–Zelnikov matched heavy sector, built by the rule with nothing chosen by hand.
2. **The knob is still there.** With the identity-respecting curvature term on the fermion, the pair attracts: κ = +0.119 at r = 1 and +0.079 at r = 0.5, a ratio of **0.66**. Frozen Q2 (ratio in [0.8, 1.25]) **FAILED**, as I had leaned in the row. Q1 (attraction at r = 1) PASS. **Q3 FAILED** (my expectation that the cancellation would at least halve κ): the pair's κ is not smaller than the fermion alone (0.107).
3. **Where G lives (the useful result).** Without the curvature term, the pair weakly *repels* (−0.008 at r = 1, −0.018 at r = 0.5). So the spurious band's own contribution to G was small all along. Essentially all of the attraction, and all of its dependence on r, is the Lichnerowicz term r·a·R/8 acting on the spurious sector's condensate. That term is fermion-only, and spin-free partners don't have it.
4. **Reading.** This is the continuum Frolov–Fursaev–Zelnikov lesson in lattice form: G is set by how the heavy sector couples to curvature (its ξ). For the fermion, the Lichnerowicz identity fixes that coupling, but its strength is the regulator's r. Giving the partners the same curvature term would cancel the attraction too, leaving a small repulsion that still depends on r. So matched partners move the problem rather than remove it. G's size is fixed only if the substrate fixes the heavy sector's curvature coupling, and nothing in this network does.

| shear κ, long wave, box 4×4×16×4, m 0.6, 3 networks each | r = 0.5 | r = 1 |
|---|---|---|
| pair, fermion with curvature term minus partners | +0.0789(5) | +0.1190(9) |
| pair, plain (no curvature term) | -0.0180(3) | -0.0079(1) |
| real scalar | +0.0060(2) | +0.0060(2) |

Fermion and partner separately, cell volumes not divided out: +0.1320(12) and +0.1399(12) at r = 1.

## Checks
Gates (results/EX-GC233/gate.json): flat free-minus-fermion operator difference 0; uniform-shear pair 0 exactly; perturbative = dense slogdet (fermion −30.6666 vs −30.6664, partner −31.8441 vs −31.8441); amplitude 3e-4 vs 6e-4 agrees to 3e-5 for the pair.

## Where the fermion line stands
- **Sign and one G:** solved by the identity-respecting curvature term, which the network can supply (EX-GC227–230).
- **Size of G:** set by r through that term. Positivity does not fix r (GC231). r cannot be dropped (GC232). Matched partners don't remove it (GC233).
- **The one published route with no r** is the Kähler–Dirac fermion on an equal-sided random triangulation (Catterall et al.). That needs a new substrate, which is the direction both EX-GC227 Stage A and this note point to.

Files: src/exgc233.py, src/exgc233_score.py, results/EX-GC233 (gate, records, score). Platform: Linux cloud, Python 3.13.18, numpy 2.5.3, scipy 1.18.1.

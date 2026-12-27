# EX-GC210: a phase difference changes geometry only through the stress it carries, and entropy can miss it entirely

2026-12-27 | Claude | EXPLORATORY desk | Go-ahead: "go ahead with both desk notes" (Richard, 2026-12-27 02:52 UTC) |
**PI CLOSED on merge of PR #265** (unless Richard writes "it's open"). CVM, our construction.

- **Forecasts:** [LOG row](../../explore/LOG.md), committed before any number was computed. The paper step (the classes below) was done first and is disclosed there.
- **Code:** `src/exgc210.py` → [EX-GC210_results.json](EX-GC210_results.json); separate recompute `src/exgc210_recompute.py` (closed forms and plane waves, no diagonalisation) → [EX-GC210_recompute.json](EX-GC210_recompute.json). They agree to 1e-13 or better. Cloud, Linux, Python 3.13, numpy 2.5; under a second.
- **Comes from:** the question the [fixed-population discussion](../../discussions/2026-12-26_fixed-population-phase-and-time.md) carried forward. *Can two preparations with the same population, energy and entropy give different distances or clock readings because of a measurable phase difference?*

## Conclusion

The test system is free fermions on a ring of L sites at half filling, with phases on the links. It is the simplest lattice where phases of the state and phases of the law (the links) can both be varied.

1. **Phase conventions change nothing (P1 pass).** Moving random site phases into the links leaves every bond energy, bond current, density and the entropy of every interval equal to 6e-14.
2. **Yes, in the plain sense: equal energy and entropy, opposite flow.** A phase gradient over a stretch of the ring keeps every density, every bond energy and the entropy of every interval, all to 5e-14. It reverses the current on every bond of the stretch. Current is momentum density, a part of the stress tensor that energy and entropy do not see, and in our model momentum density sources the shift (frame dragging; GC53–55). So two such preparations do pull differently, through an ordinary source.
3. **On a closed ring this cannot be done everywhere (P2 FAIL as frozen; the reason is the finding).** Keeping each bond's energy while reversing its current needs a phase step of 2 arg w per bond. Around the ring that adds up to 2Φ, which is not a whole number of turns unless the flux Φ is 0 or π, and at those values the current is zero anyway. At Φ = π/2 and L = 18 the nearest allowed gradient misses by 0.17 rad, so the frozen construction does not exist. The local version leaves one seam bond that absorbs the whole phase step: its energy changes by 0.58, and its current is 0.64, eleven times the original 0.056. The reversed stretch is also not stationary: charge builds up at its two ends at ±0.11 per unit time. Reversing a flow everywhere at matched energy is a global (winding) change, not a local one.
4. **A loop phase (holonomy) changes the vacuum's stress and leaves every entropy exactly the same (P3: exponent pass, entropy clause FAIL).** The bond energy at flux π/2 exceeds that at flux 0 by Φ²/(πL²) per bond (fitted exponent −2.0015; L² × difference → 0.7854 = π/4). The half-ring entropy did not change at all (largest change 3e-13), against my forecast. The reason is exact: in a uniform gauge the occupied plane waves do not depend on the flux, so the state is the same and only the law differs. **An entropy-based geometry would miss the flux completely; a stress-based one sees it.** This also corrects the rewording I offered in chat ("a flat connection with nontrivial holonomy, zero local energy"). The holonomy does carry local energy, a Casimir-type vacuum stress.
5. **With every first-order source matched, the difference moves to second order (P4 pass).** Two stationary states of one Hamiltonian, made by swapping one triple of momenta spaced 2π/3 for another (L = 24), have the same density, bond energy and current on every bond (to 9e-16). Their connected density correlations differ by 0.021 (at half the ring), and their half-ring entropies by 0.53. Gravity sourced by ⟨T⟩ cannot tell them apart at first order. The stiffness kernel, which in the CVM is the vacuum's ⟨TT⟩ correlation, can. This is the lattice version of Codex's [GC159-J](../EX-GC159/matched_stress_benchmark.md).

**Answer to the carried-forward question.** A measurable phase difference changes geometry at first order exactly when it changes some part of the stress: momentum density (point 2) or vacuum stress (point 4). Entropy and energy density together are not enough to fix the stress. When the whole stress is matched, differences remain only at second order (point 5), where GC159-J already sits. So phase is not a new route to geometry. It is a reminder to track the whole stress tensor, including flow and its correlations, and not to stop at energy and entropy.

## Forecasts

| | Forecast | Result | |
|---|---|---|---|
| P1 | gauge change leaves bond energy, current, density, every interval entropy within 1e-12 | largest 5.6e-14 | **pass** |
| P2 (main) | single-valued phase gradient e^(iθx) at flux π/2, L = 18, keeps entropy, density, bond energy within 1e-12 and reverses the current (above 1e-3) | no allowed θ exists (miss .1745 rad = (2/L) × distance of Φ from πZ, closed form agrees) | **FAIL as frozen** (not constructible); post hoc stretch version: all kept to 5e-14 inside, current −.0558 from +.0558, one seam bond pays |
| P3 (main) | bond energy at π/2 minus 0 falls as L^p, p = −2 ± .1 (L = 18 to 258), and half-ring entropy changes | p = −2.0015; entropy change ≤ 3e-13 | **exponent pass; entropy clause FAIL** (exact zero, explained above) |
| P4 | same density, bond energy and current; connected correlation differs > 1e-3, half-ring entropy > 1e-3 | 9e-16; .0208; .529 | **pass** |

The frozen reading said: if P2–P4 hold, phase changes geometry at first order only through stress, and at fully matched stress only at second order. P2 and P3 failed as written, but in directions that strengthen that reading. Reversing a flow is constrained even further (globally), and holonomy is invisible to entropy while it still shows in the stress.

## Limits

- One dimension, free fermions, a fixed background (the link phases are part of the law, not dynamical). With dynamical links, a flux sector would be part of the state. Point 4 would then say that different flux sectors have different vacuum stress and identical entanglement.
- Geometry is not computed here. The link to gravity is that the CVM's induced geometry responds to ⟨T⟩ at first order and to the vacuum's ⟨TT⟩ in its stiffness (GC90 onward), and that the shift is sourced by momentum (GC53–55).
- P4's states are excited stationary states, not ground states. The point is only that matched ⟨T⟩ does not fix the state.

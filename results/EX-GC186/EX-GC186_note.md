# EX-GC186: can CVM's counting rule hold a quantum network together? (desk, EXPLORATORY)

**PI CLOSED on merge of PR #255** (closure rule of 2026-12-24, `RESEARCH_PROTOCOL.md`).

Date 2026-12-25. Go-ahead: Richard picked "Desk: can counting hold it together" on the decision card (00:01 UTC).
Desk only: literature, prior records and one seconds-long algebra check (`src/exgc186_unimodular.py` gives
`results/EX-GC186/EX-GC186_unimodular.json`). CVM project, our construction.

## The question

GC185 left two blockers. A free quantum network falls apart: in GC32C and GC33A, positive vacuum energy deletes links
and clumps. And Einstein's scalar sign needs a constraint (GC180). CVM has one ingredient that graphity and
Kleinert–Zaanen don't use: counting, one event per unit of proper volume (GC128, GC179). Does counting fix either
blocker?

## Conclusion first

1. **Counting alone does not hold the network together.**
   - In a pregeometric network, "number = volume" defines volume. It does not constrain anything.
   - Fixing the number of points and the number of links per point was already tried in GC32C. The vacuum still
     preferred disconnected blocks, then necklaces, over lattices: U_blocks < U_necklace < U_lattice in all 12 cases.
   - GC33A's theorem explains why. With a fixed Hilbert space and positive link energies, the ground energy is monotone
     and concave in the link weights. A fixed budget then rewards uneven, clustered structure.
2. **Counting does not fix the scalar sign either.** Fixing the volume (det g = 1) removes the volume-changing
   scalar sP. It leaves the traceless partner s(P − 2k̂k̂), which is physical because a volume-changing coordinate
   change is no longer allowed. That partner has the same curvature and the same Einstein energy, −2k²s², with the
   negative sign (`EX-GC186_unimodular.json`). Kleinert–Zaanen's energy stays positive (+k²s²/2) for both. So
   unimodular counting moves the scalar from the trace into the traceless part, and the sign problem comes with it.
3. **Causal-set theory has solved a version of the falling-apart problem, but not by energy.**
   - Sums over orders are dominated by non-geometric layered orders (Kleitman–Rothschild).
   - Loomis and Carlip (arXiv 1709.00064) and Carlip, Carlip and Surya (arXiv 2209.00327) show that the discrete
     Einstein–Hilbert (Benincasa–Dowker) action suppresses two-layer and three-layer (KR) orders "superexponentially"
     in a Lorentzian path integral. The mechanism is destructive interference of the phases e^{iS}, valid in a coupling
     window, a condition on the nonlocality scale against the Planck length.
   - What remains open there: non-layered bad orders, and deriving the action from first principles.
4. **What this means for CVM.**
   - Our vacuum-selection attempts (GC32C, GC33A, GC177) were all energetic: minimise E0. GC33A's theorem rules that
     route out for positive link energies.
   - The one known mechanism that does hold a discrete spacetime together is interferential. It needs a Lorentzian
     sum and an oscillating action.
   - But it inserts the Einstein action, which is what we want to derive. The CVM-shaped question is whether a matter
     vacuum on the causal set *induces* an action that interferes non-manifold orders away. That would be Sakharov on
     causal sets. I found no record of it in the catalog, and I have not done a literature search on it yet.

## Prior work checked

- GC32C and GC33A (vacuum-selected graphs; positive-link theorem; quantum graphity, Hamma et al. graded "conditional").
- GC30A, GC31A, GC32A (causal sets graded "conditional": order plus number gives conformal geometry and scale, but no
  dynamics selects a manifold-like order).
- GC39A (counts must be the geometry).
- GC128 (counting rule derivation). GC145 (everpresent Λ, causal-set heuristic). GC179 (number = volume gives
  unimodular Friedmann). GC185 (scalar sign). GC122 (CDT, stopped on cost).

## Readings and limits

- The algebra is 3D, static and linear, as in GC185. It shows that unimodular counting does not change the sign of
  the static scalar energy. It says nothing about Lorentzian dynamics, where the scalar is a constraint.
- The causal-set results are summarised from their abstracts and conclusions, not re-derived. Their suppression needs
  the EH action, with a coupling in a window.
- Counting may still matter for Λ (GC145, GC179). That is a separate question.

## Possible next step (not started; needs a go-ahead)

A small numerical screen, "does a matter vacuum on a causal set tell manifold-like orders from layered ones?":
- Compare 2D sprinkled orders with two-layer, KR-type and antichain orders, at N of about 50 to 200.
- Compute a matter quantity defined on the order alone: the log-determinant of the retarded causal-set d'Alembertian,
  or the Sorkin–Johnston vacuum's entropy.
- Compare it with the Benincasa–Dowker action on the same orders.

This would be the first CVM test of selection by phases rather than by energy. It would need a literature check first
(induced gravity on causal sets), and its own LOG row and forecasts.

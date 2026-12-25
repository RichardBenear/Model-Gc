# EX-GC187: can one matter field's vacuum on a causal set do the job of the Einstein action? (screen, EXPLORATORY)

**PI CLOSED on merge of PR #255** (closure rule of 2026-12-24).

Date 2026-12-25. Go-ahead: "If not, then let's go ahead with the literature search and small screen." (Richard,
00:23 UTC). The LOG row with frozen forecasts and the code were committed before the run (1a01a073). Cost 12 s
(cloud, Linux). CVM project, our construction.
- Code: `src/exgc187.py`, `src/exgc187_score.py`, `src/exgc187_recompute.py`.
- Records: `EX-GC187_results.json`, `EX-GC187_score.json`, `EX-GC187_recompute.json`.

## Repo and literature check (first part of the request)

- **No earlier study built a causal set.** The causal-set-related work in this repo is:
  - GC30A, GC31A, GC32A: paper screens that grade causal sets "conditional".
  - GC40B: a 2D Poisson pair network, not an order.
  - GC121, GC127, GC128: number = volume.
  - GC144, GC145: everpresent Λ on the random substrate.
  - GC152: the Benincasa–Dowker averaging scale.
  
  None built a partial order or computed a matter field or action on one. These are now tagged "causal sets" in the
  catalog.
- **Literature.** Carlip's 2024 review ([arXiv 2405.14059](https://arxiv.org/abs/2405.14059)) lists layered-order
  suppression by the inserted Benincasa–Dowker–Glaser action as established. It names deriving that action "from
  first principles" as open, and mentions no matter-induced action. Sorkin–Johnston vacuum papers (e.g.
  [arXiv 2412.07832](https://arxiv.org/abs/2412.07832)) take the causal set as given and do not weigh orders.

## Conclusion first

**No. One scalar's vacuum is hundreds of times too weak to hold a causal set together, and its leading measure
points the wrong way.**

The orders compared, at equal size N (64 to 1024):
- sprinkled 2D causal diamonds (manifold-like);
- random two-layer orders and Kleitman–Rothschild (KR) three-layer orders, the non-geometric kinds that dominate the
  count of all orders.

| at N 1024, per N² | sprinkled | two-layer | KR |
|---|---|---|---|
| Benincasa–Dowker action S_BD | −0.0003 | **−0.498** | **−0.498** |
| log number of such orders (entropy) | — | +0.173 | +0.173 |
| matter: Γ = −Σ ln λ₊ (one-loop "induced action") | +3.3·10⁻⁴ | −6.0·10⁻⁴ | −6.0·10⁻⁴ |
| matter: tr W = Σ λ₊ (SJ "vacuum energy") | +1.0·10⁻³ | +2.5·10⁻³ | +2.5·10⁻³ |

- **Size.** The Einstein (BD) action separates layered from geometric orders by 0.5 N², more than their entropy of
  0.17 N². That is why it can suppress them. One scalar's vacuum separates them by only 0.001 to 0.0015 N², about 120
  to 190 times less than the entropy. Even ~100 fields would only reach parity, and the gap grows more slowly than N²:
  as N^1.34 for Γ, and as N^1.8 for tr W, falling.
- **Sign.** The induced-action analogue Γ is *lower* on layered orders. As a weight e^{−Γ} it would favour them, the
  wrong way. Only tr W (higher on layered orders) points the right way.
- **Phases.** Within a family, Γ varies by only about 2 (sd at N 1024), so as a phase e^{iΓ} it would barely interfere.
  BD's suppression relies on a phase per relation, which this matter measure does not have.

## Frozen forecasts (scored as registered)

| forecast | result | verdict |
|---|---|---|
| F1 sprinkled SJ spectrum λ_k ∝ k⁻¹ (slope −0.85 to −1.15), λ₁ ∝ N | slope −1.09 (−1.07 to −1.11); λ₁ ∝ N^0.996 | PASS |
| F2 \|Δ\|/N² falls by more than 30 % from N 128 to 1024, for Γ and tr W, both families | Γ: −71 % (both). tr W: −16 % (two-layer), −29 % (KR) | **FAIL** (tr W) |
| F3 BD \|S\|/N² flat within 20 % (256 to 1024) on layered; falls on sprinkled | +1.1 %, +1.0 %; sprinkled −86 % | PASS |
| F4 reading: signs and spreads | see above | — |

F2 fails on its tr W leg. The tr W gap falls with N, but more slowly than registered (N^1.8 over 256–1024).
It is still 120 times below the entropy, so the reading is unchanged. A difference growing like N² with a small
coefficient would need of order 100 matter fields.

## Separate recompute

Spectra from singular values of the real antisymmetric matrix (C − Cᵀ)/2 (scipy `svdvals`), and interval counts from
explicit loops over related pairs, on 12 orders (N 64 and 256, all three kinds). Agreement: tr W to 1·10⁻¹⁵ relative,
Γ to 6·10⁻¹³, S_BD identical. Shared: the order generator.

## Reading for the programme

- This closes the cheapest version of "Sakharov on causal sets": a single free field's vacuum, using measures defined
  by the order alone, does not induce a cohesive action. Its weight is too small and, for the log-determinant, of the
  wrong sign.
- Note that the PV regulators of the CVM (signed weights) or many species could change the coefficient, and that is
  exactly where the CVM's G came from. But they do not change the N-scaling. A matter vacuum is spectral (about one
  number per mode, N of them), while order entropy counts relations (N² of them). To compete, a matter term would
  have to act per relation, as BD does.
- **Limits.** 2D only; one massless scalar; two particular spectral measures (other choices, such as entanglement or
  massive fields, are untested); fixed N with no sum over N; layered orders with p = 1/2 only.

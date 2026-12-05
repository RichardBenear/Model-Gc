# EX-GC119 plan — a fourth Pauli–Villars field for the uniform (graviton-mass) term

2026-12-05 | EXPLORATORY | Claude | Richard: "go ahead with adding the fourth PV run" (22:00 UTC). Default cap **2 core-h**, in-run stop at 1.9. GC118 is not yet closed. CVM, our construction.

## Why

GC118 passed all six predictions, but its uniform term Π(0) = −2.75e-5 gives a tachyonic graviton mass of about 3μ. Three conditions (STr M⁰,², ⁴ = 0) remove the polynomial pieces; what survives is the next order.

## Development (pre-run, no new compute)

I fitted the per-flavour uniform term Π₀(m) from existing records (nine masses 0.1–0.6, L = 20) with a + b m² + c m⁴ + d m⁴ ln m² (+ e m⁶ …). The fits reproduce GC118's balanced value to within 1% (−2.77e-5 against −2.75e-5 measured). They cannot separate the two candidate survivors:
- the continuum cosmological-type term STr M⁴ ln M²;
- a lattice term STr M⁶.

Their forecasts for the designs below scatter by up to ±1e-5. So the run measures them rather than relying on the fits.

## Designs

Responses are linear in the flavour weights, so one set of per-mass records scores several designs. New masses are 0.7 and 0.8; 0.4–0.6 reuse GC118's records.

| Design | PV masses | Conditions | PV weights |
|---|---|---|---|
| **M6 (primary, the approved step)** | 0.4, 0.5, 0.6, 0.7 | STr M⁰,², ⁴,⁶ = 0 | −14.79, +21.06, −11.57, +2.30 |
| M4ln (variant) | 0.4–0.7 | STr M⁰,², ⁴ = 0 and STr M⁴ ln M² = 0 | −17.53, +27.91, −17.26, +3.88 |
| both (variant) | 0.4–0.8 | all five | −24.49, +50.93, −46.13, +20.22, −3.52 |

Physical fermions throughout: 0.1, 0.2, 0.3 (+1, spinor-coupled).

## Observables

Same as GC118, from `exgc118.job`: F(Q) and the ghost test; one G; speeds; and the gauge identity (full H g, ξ_t and ξ_y, balanced, L = 16). Uniform term m_g/μ = √(|Π(0)|/F(0))/μ, with the sign of Π(0).

## Scored predictions

| | Prediction | Prior |
|---|---|---|
| U1 | **M6 shrinks the graviton mass**: m_g(M6) < 0.5 × m_g(GC118) = 1.5μ | moderate |
| U2 | **The cosmological term matters**: \|Π(0)\| is smallest for "both" of the three designs | low–moderate |
| U3 | **M6 keeps GC118's passes**: F(0) > 0, no ghost below 2μ, 2K₊/K_N = 0.25 ± 5%, speeds within 5%, gauge residuals ≤ 5% | moderate–high |

**Reported, not scored:** the same observables for M4ln and both; the sign of Π(0) for each design.

## Frozen reading

- **U1 passes.** Higher supertraces are the right lever. Continue with lighter PV fields or more conditions.
- **U1 fails and U2 passes.** The survivor is the continuum cosmological-type term. It must be cancelled as a cosmological constant, by STr M⁴ ln M² = 0, which is a tuning of the PV masses.
- **Both fail.** The uniform term is set by lattice structure that no supertrace condition reaches. It needs an explicit counterterm (as in GR's Λ) or a different regulator.
- **U3 fails.** Larger PV weights damage the covariance GC118 achieved. Report which property breaks.

## Budget

- 2 new masses × (18 single responses at L = 20 + 2 bilinear jobs at L = 16) = 40 jobs, about 0.6 core-h.
- No L = 20 gauge check: it would cost about 1.5 core-h on its own. Stated as a limit.

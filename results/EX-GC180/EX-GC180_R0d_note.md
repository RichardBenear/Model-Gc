# EX-GC180 R0d: does creating new elements evade the positivity obstruction? (EXPLORATORY, desk)

**PI CLOSED 2026-12-24 16:09 UTC ("close 180"; covers the design notes, T1, T2, R0, R0b, R0c, R0d and the entropy-route note).**

Date 2026-12-24. Go-ahead: "ok, go ahead with the steps you propose" (Richard, 15:38 UTC). The LOG row with frozen
forecasts was committed before the run (3ff8fab2). CVM, our construction. Code `src/exgc180_r0d.py`,
`src/exgc180_r0d_recompute.py`; records `EX-GC180_R0d.json`, `EX-GC180_R0d_recompute.json`. Cost under 0.01 core-h.

## Conclusion first

**No. Creating elements does not change the sign of the energy cost.** I proposed that if expansion creates new
elements (a growing Hilbert space at fixed spacing, as with number = volume), the Born–Oppenheimer positivity theorem's
premise fails and GR's sign could come from positive-energy constituents. The premise does fail, but the
**variational principle** still applies to the enlarged system. Whatever state the new element arrives in, the excess
energy over the new ground state is ≥ 0. The toy confirms it: every insertion, at every speed and in every insertion
state tried, costs positive energy. So no positive-energy substrate, fixed or growing, can produce GR's negative
conformal term as an **energy** of expansion.

What survives is narrower. The derivations in the literature that get Friedmann's equation from microscopic degrees of
freedom with no negative-energy constituents (Jacobson's thermodynamic derivation, Cai–Kim, Padmanabhan) get the sign
from **entropy** or counting balance, not from an energy cost. In those, the gravitational "negative energy" is T dS
bookkeeping. That is the remaining version of Codex's preferred route: the constraint must come from counting, not from
the dynamics of a slow coordinate.

## Frozen forecasts

| forecast | result | verdict |
|---|---|---|
| F1: excess ≥ 0 at every τ and every insertion state | minimum 3.4e-7 (τ 64); 8 ramp times × cell ground state, 3 × filled site, 12 random states × 2 | PASS |
| F2: large-τ excess ∝ τ⁻² (log slope in [−2.5, −1.5], τ 16–64) | slope −4.19 | FAIL |
| F3 (reading): the energy cost of expansion by creation is positive, the opposite of GR | positive everywhere | PASS |

F2 failed because I chose the ramp badly. s = sin²(πt/2τ) has zero slope at both ends, so the leading adiabatic
excitation falls faster (close to τ⁻⁴) than the τ⁻² I forecast for a generic ramp. This is a post-hoc explanation and
was not tested. The sign result does not depend on it.

Excess energy for the cell inserted in its own ground state (N = 32, m 0.5): 0.877 (sudden), 0.768, 0.536, 0.178,
0.0121, 1.15e-4, 5.35e-6, 3.45e-7 at τ 0, 1, 2, 4, 8, 16, 32, 64. It is a local cost: N 24, 32 and 48 agree to 1e-4 at τ 16.

## Literature check (summary)

- Growing Hilbert spaces in cosmology are an active topic. Cotler and Strominger model expansion as an isometric
  encoder that adds degrees of freedom ([arXiv 2201.11658](https://arxiv.org/abs/2201.11658)). Bao, Carroll and others
  treat it as a quantum circuit that adds qubits ([arXiv 1702.06959](https://arxiv.org/abs/1702.06959)). Cohen and
  others discuss the unitarity problems ([arXiv 2203.11548](https://arxiv.org/abs/2203.11548)). None of these derives
  GR's negative conformal sign from the energy of the added degrees of freedom.
- Padmanabhan gets Friedmann's equation from dV/dt ∝ (N_surface − N_bulk), a degree-of-freedom balance
  ([arXiv 1206.4916](https://arxiv.org/abs/1206.4916); follow-ups such as
  [arXiv 1207.3515](https://arxiv.org/abs/1207.3515) and [arXiv 1304.3054](https://arxiv.org/abs/1304.3054)). There the
  expansion is driven by counting, not by energy.
- Visser's review of induced gravity ([gr-qc/0204062](https://arxiv.org/abs/gr-qc/0204062)) gives the standard picture:
  the cutoff-scale part of 1/G depends on the regulator, and a finite, regulator-independent G needs sign-alternating
  (Pauli–Villars-type) cancellations or a physical cutoff. This matches R0c.

## Checks

- **Separate recompute.** An adaptive ODE solver (DOP853, rtol 1e-11) instead of midpoint exponential steps agrees to
  4e-5, 5e-5 and 2e-4 at τ 4, 16 and 32. The differences are the midpoint step error.
- F1 is a theorem (variational principle) for the final Hamiltonian. The numbers confirm it and measure the size.

## Limits

1D, free fermions, one cell at a time, one smooth ramp shape, no gravity coupling. The toy shows the sign of the energy
cost, not the size of any induced G. It says nothing about entropy-based (counting) mechanisms, which are the
surviving route.

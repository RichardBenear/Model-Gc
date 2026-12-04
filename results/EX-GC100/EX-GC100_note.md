# EX-GC100 — must a contact span a d-simplex? (results)

2026-12-04 | EXPLORATORY | Claude | [Plan](../../spec/EX-GC100_plan.md) (with pre-production implementation notes). PI go-ahead 03:03 UTC ("go ahead"), cap 1 core-h. Used 0.038 core-h in production plus about 0.05 in development. Cloud, Linux, Python 3.13, numpy 2.x. Our construction; not LaViolette's Model G and not Chain Theory. **PI CLOSED 2026-12-04 03:18 UTC (Richard: "close 100. Plan the next").**

## Result in one paragraph

All scored predictions pass. In 2D, bodies bound by a contact fall universally only when the contact is counted over a triangle (three sites, a 2-simplex) or covariantly. Contacts counted over one, two or four sites break universal free fall by exactly the amount GC99's rule forecasts, −(3 − s)·E_int/E, from flat-lattice energies alone (agreement within 0.04% relative in the h → 0 limit). The Eötvös parameter between the loosest (ω = 0.9) and tightest (ω = 0.6) body is linear in the number of sites s and crosses zero at s = 2.9997. So "a contact is always a two-site event", which GC97 could not exclude in 1D, is ruled out: the 2-site contact gives η = −0.178, about 3,000 times the covariant value. The rule "a contact must span d + 1 sites" holds in 1D (GC97) and 2D (here).

## Scores (h → 0 limits by h² Richardson from h = 0.14 and 0.1)

| | Prediction | Measured | Verdict |
|---|---|---|---|
| B1 | residual ≤ 1e-9; FD ≤ 1e-8; g-linear ≤ 1e-6; δt ≤ 1e-5; Derrick falling with h, limit ≤ 1e-3 | 9.6e-12; 1.0e-10; 2.1e-8; 8.3e-7; Derrick falls 4× per halving, limits ≤ 1.0e-5 | **pass** |
| B2 | \|1 − Q_p/Q_a\| ≤ 1e-3, every body and weighting | ≤ 1.8e-4 | **pass** |
| B3 | C and s = 3: \|Q_p/M_i − 1\| ≤ 2e-3 | ≤ 5.7e-5 (C and s = 3 identical to first order in N) | **pass** |
| B4 | s = 1, 2, 4: Q_p/M_i − 1 within 3% of −(3 − s)E_int/E; \|E_int/E\| ≥ 0.05 at ω = 0.6 | within 0.001–0.041% for all nine; E_int/E = −0.267 | **pass** |
| B5 | η(0.9 vs 0.6) linear in s, zero at s = 3.00 ± 0.05; \|η(s = 2)\| ≥ 10 × max(\|η(C)\|, \|η(s = 3)\|) | zero at s = 2.9997; ratio 3,200 | **pass** |

| | E_int/E (limit) | Q_p/M_i − 1: s = 1 | s = 2 | s = 3 | s = 4 | C |
|---|---|---|---|---|---|---|
| ω = 0.9 | −0.0894 | +0.1787 | +0.0894 | −0.000002 | −0.0894 | −0.000002 |
| ω = 0.75 | −0.1918 | +0.3836 | +0.1918 | −0.000017 | −0.1918 | −0.000017 |
| ω = 0.6 | −0.2671 | +0.5343 | +0.2671 | −0.000057 | −0.2672 | −0.000057 |

η(0.9 vs 0.6): s = 1 −0.3555, s = 2 −0.1777, s = 3 +0.00006, s = 4 +0.1779 (forecast −0.3555, −0.1777, 0, +0.1777).

**Reading (not scored):** R1 applied per monomial of the contact (on-site |χ|⁴ as one-site events, cross terms as two-site events) falls at 1 − (2E_os + E_cross)/E as forecast: 0.13764 vs 0.13764, 0.31410 vs 0.31409, 0.48828 vs 0.48825. It is far from universal (η = −0.351).

**Separate recompute** (h² Richardson from h = 0.2 and 0.1, Q_p from the g = 5e-5 rates, Q_a rebuilt from energy pieces, and Q_p/E in place of Q_p/M_i): the same numbers within 2e-4, zero crossing at s = 2.9995. M_i/E → 1 within 4e-5 (scorer) and 8e-5 (u = 0.05 alone).

## What this means for the mechanism

1. **The contact rule scales with dimension as GC99 said.** A contact event must touch d + 1 sites, a d-simplex: 2 in 1D, 3 in 2D, and (by the same counting) 4 in 3D. Fewer sites make bound bodies fall faster in proportion to their binding energy, more sites make them fall slower.
2. **With GC97–GC99 this makes one counting rule (U) consistent with everything tested so far:** hops, masses, gauge couplings, light, and multi-fermion contacts. Under U, bodies whose binding comes from these terms fall universally because of how events are counted, with no weights chosen by hand. The one class U forbids is second-order scalars (GC99).
3. **Why it holds:** for a stationary body, Derrick scaling ties the binding energy's share to its spatial dimension (E_hop + d·E_int = 0), and U's d per extra density is exactly what keeps Q = E. The lattice confirms this to 1e-5 in the limit.

## Caveats

- 2D only; 3D is counted, not simulated. Classical fields, t = 0, static N.
- The forecast follows from the weight exponents once lattice bodies obey 2D Derrick scaling; the numerical content is that they do (to 1e-5) and that passive = active and inertia = energy hold on this lattice.
- Box L = 16: the ω = 0.9 body's edge amplitude is 1.3e-3 of its peak (energy there ~1e-6 of E).
- Development: direct Newton starts failed at ω = 0.6, so all bodies come from continuation in ω (stated before production).
- `run.log` was rebuilt from the records because the original tee failed (the folder did not exist yet); the records are the primary output.

## Next

The gauge-bound body: binding energy held in a counted gauge field (U's E² weight), no chosen weights, starting with a 1D Schwinger-type meson.

## Files

- Code: `src/exgc100.py`, `src/exgc100_score.py`, `src/exgc100_recompute.py` (separate path).
- Records: `results/EX-GC100/records/` (9 bodies).
- Outputs: `EX-GC100_results.json`, `EX-GC100_recompute.json`, `run.log`.

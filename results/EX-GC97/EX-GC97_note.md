# EX-GC97 — do matter's coupling weights follow from event counting? (results)

2026-12-04 | EXPLORATORY | Claude | [Plan](../../spec/EX-GC97_plan.md) (with pre-production implementation notes). PI go-ahead 01:47 UTC ("go ahead"), cap 1 core-h. **PI CLOSED 2026-12-04 02:27 UTC** (Richard: "close 96 and 97"). Used about 0.01 core-h (Stage B records 0.006, development and Stage A a few cpu-minutes). Cloud, Linux, Python 3.13, numpy 2.x. Our construction; not LaViolette's Model G and not Chain Theory. The Skyrme knot is a reference matter model, not Model Gc.

## Result in one paragraph

Stage A: under the counting rule R1, a term's lapse weight is the product of the tick rates of the sites it touches. R1 gives exactly the GR (covariant) weight for Dirac hops, masses and gauge couplings on hops, in any dimension. It gives the wrong weight for contact interactions where several fields meet at one site: the mismatch is N^(d(2−n)/2) for an n-fermion contact, N⁻³ for a four-fermion contact in 3D and N⁻¹ in 1D. A contact matches only when it is spread over as many sites as its covariant power (2 in 1D, 4 in 3D).

Stage B confirms the consequence numerically in 1 + 1 D. Solitary waves of a counted Dirac field are bound by an attractive contact, giving three bodies of different binding. They fall at one universal rate when the contact is weighted covariantly or counted as a two-site event: Q_p/M_i → 1.000000 ± 3e-6 as h → 0. When the contact's on-site pieces are counted as one-site events, they fall at rates 1.068, 1.221 and 1.421. Those match the forecast 1 − E_os/E (from flat energies alone) to 4e-5 relative in the h → 0 limit and to 0.5% at h = 0.05. The Eötvös parameter between the loosest and tightest body is −0.352, against −0.353 forecast, and about 400 times the covariant value at h = 0.05.

So event counting does not reproduce every coupling weight automatically. It reproduces them for hop-, mass- and gauge-type terms, and it predicts a specific, measurable violation of universal free fall for one-site contacts.

## Scores

| | Prediction | Measured | Verdict |
|---|---|---|---|
| A1 | R1 = covariant for hop, mass, link-gauge; mismatch for on-site contacts, m = d(2 − n)/2 | hop, mass and link phase: m = 0 in 1D and 3D; on-site four-fermion: m = −1 (1D), −3 (3D); six-fermion: −2, −6 | **pass** |
| B1 | Q_a FD ≤ 1e-8; Q_p g-linear ≤ 1e-6, δt ≤ 1e-5; \|E_hop + E_int\|/E ≤ 1e-3 at h = 0.05 | FD 6.5e-11; linearity 2.9e-12; δt 1.3e-7; Derrick 1.8e-4 | **pass** |
| B2 | \|1 − Q_p/Q_a\| ≤ 1e-3 at h = 0.05 for all bodies and couplings, decreasing with h | decreases exactly as h² (ratio 4.0 per halving), but at h = 0.05 it is 3.7e-4 (ω 0.9), 1.2e-3 (ω 0.7), 1.9–2.0e-3 (ω 0.5) | **FAIL** (bound too tight; risk disclosed before production) |
| B3 | C and R1-nn: \|Q_a/M_i − 1\| ≤ 2e-3 at h = 0.05, decreasing | 3.2e-4, 8.2e-4, 1.1e-3, decreasing as h² | **pass** |
| B4 | R1-site: Q_a/M_i − 1 within 3% of −E_os/E at h = 0.05; \|E_os/E\| ≥ 0.05 at ω 0.5 | 0.0688 vs 0.0684 (+0.5%), 0.2221 vs 0.2211 (+0.4%), 0.4227 vs 0.4213 (+0.4%); E_os/E = −0.42 | **pass** |
| B5 | \|η_R1-site(0.9 vs 0.5)\| ≥ 10 × max \|η\| of C, R1-nn | −0.352 vs 9.0e-4 (390×) | **pass** |

**B2 failure.** The gap between passive and active charge is the lattice momentum's O(h²) error: the same-sublattice central difference over 2a. It falls by exactly 4 per halving of h, and the h² Richardson limits are |1 − Q_p/Q_a| ≤ 3.2e-6 for every body and coupling (separate recompute). The 1e-3 bound at h = 0.05 was too tight for the tighter bodies. The development run had shown this was marginal, and that was disclosed before production; the bound was not changed. Physically, passive = active holds in the limit, as the action principle requires.

## h → 0 limits (separate recomputation, h² Richardson from h = 0.1 and 0.05)

| ω | E_os/E | C and R1-nn: Q_p/M_i | R1-site: Q_p/M_i | forecast 1 − E_os/E |
|---|---|---|---|---|
| 0.9 | −0.0684 | 1.0000000 | 1.068420 | 1.068424 |
| 0.7 | −0.2211 | 1.0000001 | 1.221113 | 1.221138 |
| 0.5 | −0.4213 | 0.9999966 | 1.421204 | 1.421255 |

Other readings: M_i/E → 1 (0.99970, 0.99927, 0.99909 at h = 0.05); the boosted energy H/γ matches E to 1e-5; C and R1-nn agree identically to first order in N, as expected.

## What this means for the mechanism

1. **Derived, not chosen:** the lapse weights of propagation (hops), mass and gauge couplings riding on hops follow from counting alone, in any dimension. Matter built only from these falls universally because of counting, with no equivalence principle put in. This covers 89's Dirac fermion and any gauge interaction placed on its hops.
2. **A selection rule:** a contact interaction respects universal free fall only if its lattice event touches exactly as many sites as its covariant power: (1 − d) + d n/2 for n fermion fields, which is 4 sites for a four-fermion contact in 3D. A one-site contact breaks universality by a forecastable amount. Bodies bound by such a contact fall faster in proportion to their on-site binding energy. In a counted-lattice world, Eötvös experiments would therefore restrict the microscopic interactions to hop- and gauge-type ones, or to contacts with exactly the right spread.
3. **The Skyrme knot** (75–96) is a contact-type effective theory. Its unit-norm field has no count normalisation, so R1 gives no unique weights for it. 75's weights are the covariant ones and stand as an assumption about the knot's microscopic origin, for example a counted gauge theory underneath. 96's equivalence-principle result holds for those weights; it is not derived from counting.
4. **Next step suggested by the frozen interpretation:** a body bound by a counted link-gauge field. That needs no chosen weights, and its universality would then be a genuine prediction of counting. In 1 + 1 D this is cheap: a counted Dirac pair bound by a U(1) link field, the Schwinger-model meson.

## Deviations and notes

- **B4 restated before production.** On a staggered lattice the Lorentz-scalar contact spans a cell, so R1-site mismatches only its on-site monomials. The forecast became −E_os/E rather than −E_int/E (implementation notes, committed before the run).
- **B2 fails as described above.** It is not re-scored.
- The FD check was changed to piece-by-piece differencing with step 0.1 before production (exact for weights quadratic in N).

## Files

- Code: `src/exgc97_stageA.py`, `src/exgc97.py`, `src/exgc97_score.py`, `src/exgc97_recompute.py` (separate path: rebuilds Q_a from the stored energy pieces and exponents, Q_p and M_i from raw rates and boost momenta, and computes h² limits).
- Records: `results/EX-GC97/records/` (9 bodies × 3 couplings). Outputs: `EX-GC97_stageA.json`, `EX-GC97_results.json`, `EX-GC97_recompute.json`, `run.log`.

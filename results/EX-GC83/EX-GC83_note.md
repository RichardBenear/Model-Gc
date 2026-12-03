# EX-GC83 — does the lattice close the dilation balance? (results)

2026-12-02 | EXPLORATORY | PI CLOSED 2026-12-03 (Richard: "close 82-84") | Claude | Plan `spec/EX-GC83_plan.md`, Revision 1 (after the Codex plan review; PI go-ahead 17:57 UTC; cap raised to 3.6 core-h at 18:31 UTC when the h = 0.15 runs proved slower than projected). Ran in the cloud (Linux, 4 cores). About 3.54 core-h (3.48 for six runs, the rest for states and the snapshot stage). Our construction; not LaViolette's Model G and not Chain Theory. The Skyrme knot is a reference matter model, not Model Gc.

## Conclusion first

- **The lattice closes the dilation balance exactly once ~~its own lattice force~~ the residual F is counted** [Correction after the Codex review: F is the mismatch between one canonical momentum derivative and one face-averaged stress divergence. Calling it a physical substrate force would need independent evidence that these are the right discrete momentum and traction. Because F is built from the same fields, this closure mainly validates differentiation, signs and quadrature]. For every state, spacing and aperture, the change in D over 0–2 matches the time-integrated stress, face-measured surface flux and lattice force to 5e-5E (8e-5E at worst). The bookkeeping is complete: nothing else carries dilation.
- **82's early identity drift is accounted for, by ~~that lattice force~~ the residual F and the effective boundary term.** ~~For the stretched knot the two differ by 0.005E (0.0207 vs 0.0263). That difference is not explained; one candidate is that 82's sums included the fixed wall sites (not checked).~~ [Correction after the Codex review: the matched comparison is Δρ = −ΔF + Δ(B − K), not −ΔF alone. Over t = 0–2 at h = 0.2: compressed −0.023531 measured vs −0.023509 + 0.000000; stretched +0.026291 vs +0.020697 + 0.005722 (B − K carries about 22%); relaxed +0.000055 vs +0.000021 + 0.000025. The last ~1e-4E for the stretched knot is 82 summing Q − E over all sites (GC83 uses movable sites) plus 82's sampled derivative. No further term is needed. This covers 82's first two time units only.]
- **F ~~shrinks like h²~~ decreases on refinement, compatibly with h²** [Correction: two spacings cannot fix an exponent or show that F vanishes]. From h = 0.2 to 0.15, its change over 0–2 falls by 0.56 (compressed) and 0.61 (stretched), and the relaxed knot's static lattice force falls by 0.51 (h² gives 0.56).
- **What ~~the lattice force~~ F is (interpretation, corrected after the review).** A lattice with only whole-step translations leaves a residual force density f = Ṗ + ∇·T. For a static lattice knot this force balances the knot's nonzero stress trace, so the knot's lattice active-mass excess Q − E (75's 6.4% / 3.5%) is ~~exactly minus this force moment (plus a surface term that is negligible for the whole box)~~ given by Q − E = Ḋ + B − K − F, which reduces to −F only when Ḋ and B − K are negligible [Correction after the Codex review]. The excess depends on the knot's shape: −F = 0.079E compressed, 0.058E relaxed and 0.041E stretched at h = 0.2. It halves at h = 0.15.
- **Meaning for the mechanism.** In the continuum limit F → 0, so the continuum identity Q = E + dD/dt is recovered, and with it the argument that a bound body's stress averages out (D stays bounded). On a finite lattice a bound body gravitates as its energy plus a shape-dependent excess −F − B that falls as h². So 82's failure of P4 was this lattice term, not a failure of the dilation argument. The next binding test should ~~read Q against E − F~~ report the raw mean of Q − E, ΔD over the window, mean B − K and mean F separately, at two spacings [Correction after the Codex review].
- **Registered outcome: R1 failed**, as the pre-run note foresaw. The relaxed knot is not static on the 9.6 box (its tail relaxes after padding), so F + S = 0.005E instead of 0 ± 0.002E. R2–R6 pass. Strictly, the decision rule's pass branch (R1, R2, R3) is not met. Its content (R2: the drift is the lattice force; R3: it decreases with h) holds.

## Scores (registered, Revision 1, not re-scored)

| | Quantity | Prediction | Result | |
|---|---|---|---|---|
| R1 | relaxed knot F_box + S_box at t = 0 | 0 ± 0.002E | 0.0050E (h 0.2), 0.0056E (h 0.15) | **FAIL** (knot not static on the padded box: Ḋ_box = 0.005E) |
| R2 | ΔD − ∫(S + K − B)dt − ∫F dt, box, h = 0.2 | ±0.002E | +4.0e-5, −4.7e-5, −7.8e-7 E (c, d, r) | pass (second clause ill-posed; see below) |
| R3 | \|F(2) − F(0)\| ratio h 0.15 / h 0.2, stressed | < 1 (scored, above 1e-3E floor) | 0.555 (c), 0.608 (d) | pass |
| R4 | relaxed static F ratio h 0.15 / h 0.2 | 0.60 ± 0.10 | 0.513 | pass (check of R1's basis) |
| R5 | core balances r < 4, r < 6, both h | ±1e-3E | at most 6.0e-5E | pass (consistency) |
| R6 | ‖f‖/(‖Ṗ‖ + ‖∇·T‖), relaxed knot | decreases with h | 0.9990 → 0.9973 | pass (uninformative: for a nearly static knot f ≈ ∇·T, so the ratio is near 1 by construction) |

**R2 plan error.** R2's second clause asked the predictive residual to "be the size of 82's drift (0.02–0.03E)". The residual is a time integral (∫F over 2 time units, about 0.1E), while 82's drift is an instantaneous value, so the clause compares quantities of different kinds. It is not scored. The well-posed comparison, −[F(t) − F(0)] against 82's ρ(t) − ρ(0), is reported above as post hoc.

## Tables

Per state at t = 0 and the change over 0–2 (box, E-normalised):

| h | state | S = Q − E | F(0) | F(2) − F(0) | ∫F dt | balance mismatch |
|---|---|---|---|---|---|---|
| 0.2 | compressed | 0.163 | −0.0794 | +0.0235 | −0.139 | 4.0e-5 |
| 0.2 | stretched | −0.047 | −0.0410 | −0.0207 | −0.095 | −4.7e-5 |
| 0.2 | relaxed | 0.063 | −0.0584 | 0.0000 | −0.117 | −7.8e-7 |
| 0.15 | compressed | 0.137 | −0.0409 | +0.0130 | −0.070 | 4.3e-5 |
| 0.15 | stretched | −0.079 | −0.0204 | −0.0126 | −0.049 | −7.6e-5 |
| 0.15 | relaxed | 0.035 | −0.0296 | 0.0000 | −0.059 | −7.7e-7 |

Cores: at t = 0 the surface term B is 0.010–0.023E at r = 4 and 0.006–0.011E at r = 6, so the core identity needs it, as Codex said. With it included, the core balances close as well as the box. Enclosed energy at t = 0: r < 4 holds 98.4–99.4% of E, r < 6 holds 99.6–99.9%.

## Checks

- C1 Σ(q − H − T_ii) = 0: ≤ 4e-17 (the Codex identity, confirmed on the evolved states).
- C2 surface and volume forms agree: ≤ 1e-16; sign test on an asymmetric tensor 4e-16 relative (pre-run).
- C3 ε-independence of Ṗ: 4e-12.
- C4 Ṗ = ∂P/∂v·a at t = 0: 6e-23 (pre-run, h = 0.2).
- C5 energy drift ≤ 4.1e-11 relative; |ΣP| ≤ 8.1e-10 (bound 1e-7).
- Instantaneous balance Ḋ = S + K − B + F at every snapshot: ≤ 5e-17E (an identity of the definitions; checks code). ∫Ḋ dt against ΔD: 7.6e-5E (quadrature).
- C6 separate recomputation (`src/exgc83_recompute.py`, own loops and quadrature): balance mismatches, F(0), S(0) and ΔF agree with the summary to rounding.

## Codex review (2026-12-02)

`review/EX-GC83_codex_review.md` (revision c5dd6b2) re-integrated the saved snapshots and reproduces the scores: R1 fails, R2–R6 pass, R2's second clause unscored, R6 has little diagnostic power. It resolved the stretched-knot discrepancy (above) and corrected three overstatements: F is a numerical mismatch for one momentum/traction choice, not shown to be a physical force; two spacings do not fix an exponent; and the source relation is Q − E = Ḋ + B − K − F, so "Q against E − F" needs both Ḋ and B − K negligible. Its next step: prepare the relaxed control on the evolution box and verify it is stationary (Ḋ and the surface term), then the multi-cycle test with both core radii, a verified reflection-free window, frozen successive cycle averages, and the raw mean of Q − E, ΔD/window, mean B − K and mean F reported separately. A third spacing only if a convergence law becomes part of a claim.

## Limits

T = 2 (a quarter of a breathing cycle), so this establishes the bookkeeping, not the cancellation. One momentum definition (canonical) and one flux (the stencil's site stress, face-averaged); another discretisation would split F and B differently but not their sum. Two spacings show a decrease close to h², not an order. Flat evolution, B = 1 Skyrme reference matter, spherical stress only.

## Files

`src/exgc83.py`, `src/run_exgc83.sh`, `src/exgc83_summary.py`, `src/exgc83_recompute.py`; records `results/EX-GC83/run_h{0.2,0.15}_{c,d,r}.json`, `snap_h0.2.json`, `states_*.json`, `summary.json`, `recompute.json`, logs.

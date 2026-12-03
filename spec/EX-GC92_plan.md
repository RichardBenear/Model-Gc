# EX-GC92 plan — a prospective, held-out test of the planar source–probe force in the Dirac–Kähler sea

2026-12-03 | EXPLORATORY | Claude | Planned 2026-12-03 at the PI's request ("write the plan and close 91"). **PI go-ahead 2026-12-03 14:51 UTC ("go ahead", on Revision 1).** **Revision 1 (2026-12-03, after the Codex plan review) is at the end and overrides the text above where they differ.** Follows the Codex 91 review's next experiment. Our construction; not LaViolette's Model G and not Chain Theory.

## Question

91 failed its registered test because the charges were extrapolated linearly over a strongly curved range. The exact weak-source limit is Q/δm = −5.55906; the fit gave −2.484. Post hoc, predictions built from each strength's actual charge matched the N-mediated energy within 1%.

This study asks the same question again, prospectively:
- at new, weaker strengths not used in 91;
- with the charges calibrated at those strengths before any pair energy is computed;
- with no fit.

Does 90's vacuum kernel predict the N-mediated energy, and the one-site force, between two static planar sources?

## Setup (frozen; same as 91 unless stated)

- **Matter, vacuum, box:** the same as 91.
  - DK sea only, m = 0.2, vertex LNO subtraction.
  - L_x = 32 periodic, transverse 32 × 32.
  - N depends on x only, with its mean held at 1.
  - Code: 91's `energy`, `minimise` and `predict`, imported unchanged.
- **Rules:** G (geometric cell rate) and A (arithmetic).
  - Kernels: Π_G is 90's archived kernel. Π_A is the kernel computed in 91, read from `results/EX-GC91/EX-GC91_results.json`.
- **Sources (held out):** equal source and probe strengths, δ ∈ {0.03, 0.02, 0.01}. All are weaker than any strength used in 91. The defect is the one used in 91.
  - Equal strengths make d and L − d the same configuration up to translation and exchange. This gives a symmetry the sources actually have (Codex).
- **Separations:** d = 4, 5, …, 16, plus d = 20 and 22 for the exchange check.

## Step 1: calibration, computed and saved before any pair energy

**C1, weak-limit charge profile.**
- Compute the mixed derivative q⁽¹⁾(x) = ∂²E_ren/∂N_x∂δm at δm = 0 directly.
  - Use symmetric ±h Hellmann–Feynman charges, with h = 1e-3, 5e-4 and 2.5e-4.
  - Combine the first two and the last two with Richardson extrapolation.
- This is done for both rules.

**C2, actual-strength charges.**
- Compute the Hellmann–Feynman charge profile q_δ(x) at N = 1 for each δ, both rules.
- The full profile is used, including its nonzero modes.

**C3, precision floor.**
- Take one fixed smooth non-uniform N profile, N = 1 + 0.01 cos(2πx/L) + 0.003 sin(6πx/L).
- Evaluate E_ren with a single 0.01 defect, with the profile and the defect translated together by s = 0, 7 and 13.
- By translation symmetry these three energies are equal, so their largest spread measures round-off. A pre-run check gave about 6e-11.
- The floor is ε = 10 × that spread × 2. The factor 2 covers the four-term connected difference.

**Predictions, from inputs fixed here.**
- For each rule, δ and d:
  - E_pred(d) = predict(q_δ, roll(q_δ, d), Π) (91's formula).
  - F_pred(d) = E_pred(d + 1) − E_pred(d).
- A weak-limit reading uses δ²·predict(q⁽¹⁾, roll(q⁽¹⁾, d), Π).
- Everything is written to the results file and flushed before the first pair run.

## Step 2: measurement (independent of the kernel)

- **Configurations.** For each rule and δ:
  - none (E = 0 exactly at N = 1 under LNO; it is still run);
  - a single defect, which serves as both source alone and probe alone (equal strengths, related by translation);
  - a pair at every d.
- **Relaxed and fixed-N energies.** Each configuration is relaxed by 91's minimiser (preconditioned by A⁻¹; projected gradient ≤ 1e-10). Each also gets a fixed-N (N = 1) energy.
- **Interaction:**
  - E_int = E(pair) − 2E(single) + E(none);
  - E_dir is the same combination at N = 1;
  - E_N = E_int − E_dir.
- **Force:** F(d) = E_N(d + 1) − E_N(d) for d = 4..15. A positive F means the probe is pulled toward the source.
- **Restart check:** for one configuration (G, δ = 0.03, d = 8), relax from a perturbed start, N = 1 + 0.005 sin(4πx/L), as well as from N = 1.

## Predictions

The tolerance for a predicted quantity X at one point is tol(X) = r·|X_pred| + a·max_d|X_pred| + ε. Here r is a relative part, a is an absolute part scaled to that δ's largest predicted value, and ε is the C3 floor.

| | Quantity | Prediction | Role |
|---|---|---|---|
| P1 | C1 plane sum Σ_x q⁽¹⁾(x), both rules | −5.55906 within 1e-5 relative; the two Richardson estimates agree to 1e-6 relative (max norm over x) | the weak limit is computed, not fitted (Codex) |
| P2 | C3 floor ε | ≤ 2e-9 | energies resolve the pair differences |
| P3 | convergence: projected gradient ≤ 1e-10 and mean 1 to 1e-13, every run; restart energies agree within ε | holds | stationary, start-independent |
| **P4** | **E_N(d) vs E_pred(d), d = 4..16, every δ, both rules** | **within tol with r = 1%, a = 0.2%** | **the kernel predicts the mediated energy** |
| **P5** | **F(d) vs F_pred(d), d = 4..15, every δ, both rules** | **within tol with r = 1.5%, a = 0.3%** | **the kernel predicts the force** |
| **P6** | **sign: F(d) > 0 at d = 4..15, every δ, both rules** | **attractive** | **like sources attract through N** |
| P7 | exchange: E_N(12) vs E_N(20), and E_N(10) vs E_N(22), equal strengths | equal within ε | box symmetry the sources have |
| P8 | strength trend: signed residual ρ(δ) = E_N(16)/E_pred(16) − 1. Ratio ρ(0.01)/ρ(0.03), each rule | between 0.2 and 0.5 (∝ δ gives 0.33) | the residual is a higher-order source correction |
| P9 | rule contrast: E_N,A/E_N,G vs E_pred,A/E_pred,G at d = 8..16, every δ | within 1% | the cell-rate rule sets the mediated coupling |

Scoring rules:
- A point where |F_pred| < 3ε is reported but not scored in P5 or P6. The plan expects none, though the margin is thin at d = 15: the smallest predicted F at δ = 0.01 is roughly 1e-8 (scaled from 91), against ε ≈ 1.2e-9. Any excluded point is listed.
- Near the energy zero crossing (d ≈ 6–7), P4 relies on its a-term by design.

**Readings (not scored):**
- The weak-limit prediction δ²·(q⁽¹⁾ bilinear) vs the measured E_N at each δ. This shows the size of the charge nonlinearity.
- The direct fixed-N term vs E_N at each d.
- Σ_x q_δ(x)/δ vs −5.55906.
- The long-wave (K only) prediction.

## Frozen interpretation

- **P4–P6 hold:** with charges calibrated at the strength actually used, and no fit, 90's vacuum kernel predicts both the N-mediated energy and the attractive force between independently calibrated static planar sources, under both cell-rate rules.
  - That closes the planar mechanism test.
  - The next step (Codex) is finite sources in 3D for the spatial law. A planar result alone cannot establish gravity between bound particles.
- **P6 holds but P4 or P5 fails:** attraction is robust, but the linear-response kernel is not the whole N-mediated interaction at these strengths. Diagnose with P8 (the higher-order source correction), P2 (precision) and the direct term.
- **P6 fails:** the attraction seen in 91 does not survive at weaker strengths, and the induced-gravity reading fails for these sources.
- **P1 fails:** the calibration, the derivation, or the code's charge disagrees with the exact weak limit. Report it before reading any force result.

## Budget

91 used 0.63 core-h for 248 energy jobs. This plan needs:
- calibration: 6 charge pairs plus 3 floor energies per rule;
- 2 rules × 3 δ × (1 single + 15 pairs) relaxed runs, plus as many fixed-N runs;
- one restart run.

That is about 200 jobs, or about 0.5–0.7 core-h in the cloud. **Cap 2 core-h**, with an in-run stop at 1.8 core-h of CPU.

## Limits

Planar static sources (a 1D Green function, not 1/r); static N; DK sea only (no scalars); mass-defect sources, not particles or knots; one mass (0.2); one box; LNO at vertices assumed; G in lattice units. The same code and kernel as 91, so this is a held-out prospective replication, not an independent implementation.

## Revision 1 (2026-12-03, after the [Codex plan review](../review/EX-GC92_plan_codex_review.md); before any run)

Codex recommended proceeding after three changes. Strengths, kernels, separations and predictions P1–P9 otherwise stay as above. **The primary observable is now the one-site force; the mediated energy is a companion test.**

### R1. Calibration record, frozen before any pair job

- Step 1 writes a separate file, `results/EX-GC92/EX-GC92_calibration.json`, and the driver refuses to start pair jobs until it exists. A restart re-reads it and never rewrites it.
- It holds: the kernels; the charge arrays q⁽¹⁾ and q_δ; every E_pred and F_pred; the precision floors (R2); the exclusion mask; and the **local allowance** tol/|F_pred| and tol/|E_pred| at every scored point.
- **P1 profile check, normalised:** max_x |q⁽¹⁾_{(h,h/2)} − q⁽¹⁾_{(h/2,h/4)}| / max_x |q⁽¹⁾| ≤ 1e-6. The plane sum alone cannot validate the force input, because the zero mode is projected out of the prediction. The finite-strength profiles q_δ stay the inputs to P4 and P5.

### R2. Precision of the actual observable

- **Force evaluated without the single-defect energies.** Let Δ(d) = E_relaxed(pair at d) − E_{N=1}(pair at d). Then F(d) = Δ(d + 1) − Δ(d) exactly, since the single-defect and empty terms cancel. F is computed this way.
  - As an accounting check, F is also computed by differencing the full connected E_N. The two must agree within ε_F.
- **Block-wise differencing.** The energy routine also returns per-transverse-class contributions and the per-x LNO terms. Δ is formed by differencing class by class and summing with `math.fsum`, before the extensive sea totals are formed.
- **Precision control, independent of the scored results.** This uses a synthetic two-defect configuration at δ = 0.01 with d = 8 and d = 15, a prescribed (not relaxed) profile N = 1 + 0.01 cos(2πx/L) + 0.003 sin(6πx/L), and the defects translated together with the profile by s = 0, 7 and 13.
  - It is evaluated under two block summation orders (forward and reversed class order).
  - It produces Δ_syn and F_syn by the same paired differences used for the scored F.
  - ε_Δ is the largest spread of Δ_syn over translations and orders.
  - If the observed spread is exactly zero, ε_Δ = 1e-12. Otherwise ε_Δ = 3 × the spread.
- **Propagation, linear and conservative.**
  - ε_F = 2ε_Δ.
  - ε_E = 3ε_Δ, since E_N = Δ(d) − 2Δ_single.
  - A ratio X/Y gets a relative error ε_X/|X| + ε_Y/|Y|.
- **P2 (revised):** ε_F ≤ 2e-9. The 91-style single-energy translation spread is kept as a reported diagnostic. It cannot bound a translation-invariant bias, so it no longer sets the floor.
- **Restart (P3).** 91's minimiser always starts at N = 1. A wrapper in `exgc92.py` repeats the same update from an explicit initial profile, N₀ = 1 + 0.005 sin(4πx/L), for G, δ = 0.03, d = 8. Its Δ must agree with the N = 1 start within ε_Δ.

### R3. What the scores can and cannot establish

- **P5's allowance is not 1.5% everywhere.** Its absolute and floor terms dominate the weak tail. Codex's pre-run estimate is about 16% (G) and 12% (A) at d = 15 for δ = 0.01. The calibration record publishes every local allowance before the pair runs, and the note reports them beside each pass.
- **P6 (revised): three labels at each point.**
  - Resolved attractive: F > 3ε_F.
  - Resolved sign reversal: F < −3ε_F.
  - Unresolved: anything in between.
- P6 passes if no point is a resolved reversal and every point with |F_pred| ≥ 3ε_F is resolved attractive. An unresolved point does not count as loss of attraction. It narrows the tested domain, which the note states explicitly.
- The sign test (P6) and the amplitude test (P5) are reported separately.
- **Control gating.** These rules are fixed before the run:
  - P1 failure invalidates the whole quantitative result (P4, P5, P8, P9).
  - P2 failure invalidates P4 and P5 at every point where 3ε_F ≥ 10% of |F_pred|. Sign labels are kept.
  - A P3 failure in any run invalidates that run's (rule, δ) set.
  - A P7 failure invalidates that (rule, δ) set.
  - Physical conclusions from P4–P6 are drawn only from sets whose controls pass.
- **P8 (revised).** The three signed residuals E_N(16) − E_pred(16) are reported, each with ε_E. The ratio ρ(0.01)/ρ(0.03) is scored only if both residuals exceed 10ε_E and share a sign. Otherwise P8 is inconclusive. A P4 or P5 failure is not attributed to a cubic correction on the strength of this ratio alone.
- **P9 (revised).** The A/G energy ratio carries the propagated errors of both rules. A P9 miss with both rules' P5 passing is reported as a rule-dependent effect beyond the kernel ratio. It does not overturn either rule's P4 or P5 result.

### Frozen interpretation (addendum)

- **A pass** is a prospective quantitative result for **equal, static planar DK mass defects in one periodic box**: the force sign, and its amplitude within the published local allowances. It would justify localized 3D sources next. It is not a test of mobile particles or bound knots.
- **P6 alone passes:** report the observed attraction and keep the quantitative discrepancy.
- **Precision limits only the weakest tail:** name those points and keep the result where it is resolved.

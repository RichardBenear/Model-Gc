# EX-GC92 note — prospective, held-out planar force test in the Dirac–Kähler sea

2026-12-03 | EXPLORATORY | Claude | [Plan](../../spec/EX-GC92_plan.md) (Revision 1; PI go-ahead 14:51 UTC) | Run: `python src/exgc92.py` (4 workers, cloud) · recomputation `python src/exgc92_recompute.py` | 0.42 core-h (cap 2). **PI CLOSED 2026-12-03 15:41 UTC**, with the Codex review corrections applied. Our construction; not LaViolette's Model G and not Chain Theory.

## Conclusion first

**Every primary prediction passed, under both cell-rate rules, at all three held-out strengths.**
- The charges were calibrated at the strengths used, and the calibration record was committed before any pair energy (commit `1446996`).
- With no fit, 90's vacuum kernel predicts the N-mediated energy between two equal static planar defects within 0.70%. It predicts the one-site force within 0.75%.
- The force is resolved attractive at every separation d = 4–15.
- The disagreement shrinks in proportion to strength: the force's worst miss is 0.75% → 0.52% → 0.27% (G) at δ = 0.03 → 0.02 → 0.01.

**Scope.** This is a prospective quantitative result for **equal, static planar DK mass defects in one periodic box** (a 1D Green function). It is not a test of the 1/r law, of mobile particles, or of bound knots.

**Two items to flag:**
- P8 is inconclusive for rule G, as its pre-set resolution rule required.
- The accounting cross-check on the force did not meet its registered agreement. It agreed to within 2.4e-10, not the required 5.1e-11. This is the round-off-prone route that Revision 1 replaced; the scored forces use the block-differenced route (details below).

## Registered scores

| | Quantity | Prediction | Result | Verdict |
|---|---|---|---|---|
| P1 | weak-limit plane sum Σq⁽¹⁾, both rules | −5.55906 within 1e-5; profile convergence ≤ 1e-6 | −5.5590579 (3.9e-7 from −5.55906; 2.4e-8 from the exact −5.5590577); convergence 2.9e-9 | **pass** |
| P2 | force floor ε_F | ≤ 2e-9 | 5.1e-11 (Δ spread 8.5e-12 → ε_Δ = 2.6e-11) | **pass** |
| P3 | gradient ≤ 1e-10, mean 1 to 1e-13; restart within ε_Δ | holds | max gradient 9.7e-11; mean ≤ 2.2e-16; ≤ 5 iterations; restart differs by 2.17e-11 vs ε_Δ 2.56e-11 | **pass** (restart margin thin) |
| **P4** | **E_N vs E_pred, d = 4–16** | **within tol (1% + 0.2% abs + ε)** | worst \|rel\|: G 0.70 / 0.50 / 0.26%; A 0.57 / 0.42 / 0.24% (δ = 0.03 / 0.02 / 0.01) | **pass, all 6 sets** |
| **P5** | **F vs F_pred, d = 4–15** | **within tol (1.5% + 0.3% abs + ε)** | worst \|rel\|: G 0.75 / 0.52 / 0.27%; A 0.64 / 0.45 / 0.24%. No point excluded. Local allowances ~~1.5–8.8%~~ 1.80–8.79% [Correction, Codex 92 review: 1.5% is only the relative term of the tolerance; the smallest effective allowance is 1.80%] (largest at d = 15) | **pass, all 6 sets** |
| **P6** | **sign, three labels** | **resolved attractive everywhere** | all 72 points resolved attractive. Smallest F = 1.06e-8 (G, δ = 0.01, d = 15), which is about 200 ε_F | **pass** |
| P7 | E_N(12) = E_N(20), E_N(10) = E_N(22) | within ε_E = 7.7e-11 | largest difference 2.5e-11 | **pass** |
| P8 | ρ(0.01)/ρ(0.03) at d = 16 | 0.2–0.5 if resolved | A: 0.312 (resolved), **pass**. G: residual at δ = 0.01 is −2.5e-10, below 10ε_E | A pass; **G inconclusive** |
| P9 | A/G energy ratio vs kernel ratio, d = 8–16 | within 1% + propagated error | worst 0.08 / 0.05 / 0.03% | **pass** |

All controls (P1, P2, P3, P7) passed in every (rule, δ) set, so no result is gated out.

**Accounting check (Revision 1, R2), not met.**
- The registered requirement was that F from the class-differenced Δ and F from differencing the full connected energies agree within ε_F = 5.1e-11. They agree only to 2.4e-10 at worst (G, δ = 0.03).
- The connected route forms plain sums of extensive sea totals. Its round-off matches the single-energy translation spread measured in calibration, 1.2e-10, which is the reason Revision 1 moved the scored force to block-wise differencing.
- The gap is at most 3.8% of the local force tolerance and 0.31% of the measured force at any point. So it does not change any P5 or P6 verdict. It does show that ε_F bounds only the block-differenced route.

## Readings (not scored)

- **Charges are nonlinear even here.** Q/δ = −6.378, −6.091 and −5.818 at δ = 0.03, 0.02 and 0.01, against −5.559 at the limit.
  - The pure weak-limit prediction δ²·(q⁽¹⁾ bilinear) underestimates the measured E_N by about 30%, 19% and 9% respectively.
  - So the kernel needs the charges at the actual strength. The linear-response step from charges to interaction is accurate to a few tenths of a percent; the charge itself is not linear in δ at the 10% level.
- **Residuals scale with strength.**
  - The signed residual at d = 16 is ρ = −8.1e-4, −5.2e-4 and −2.6e-4 (G), and −1.58e-3, −1.02e-3 and −0.49e-3 (A).
  - That is about ∝ δ, as expected for a higher-order (source² × probe) correction. Post hoc, G's ratio is 0.32, but it is registered as inconclusive.
- **The long-wave (K only) prediction** and the direct fixed-N term are archived in the calibration and results files. [Codex 92 review: substituting the long-wave prediction for the full kernel still gives worst force errors of 0.747%, 0.517% and 0.264% (G), so this benchmark has little power to distinguish the finite-wavevector kernel from its leading gradient term.]

## Separate recomputation

`src/exgc92_recompute.py` uses neither the exgc91 nor the exgc92 code.
- It rebuilds E_N from the raw Δ records.
- It builds its own mean-zero periodic Green matrix as an explicit cosine sum from the archived kernel.
- It contracts the saved charge arrays against that matrix.

Results:
- Its predictions match the driver's to 2.6e-13.
- It reproduces the worst energy misses (G 0.70 / 0.50 / 0.26%; A 0.57 / 0.42 / 0.24%) and force misses (G 0.75 / 0.52 / 0.27%; A 0.64 / 0.45 / 0.24%).
- It confirms attraction at every d.

Shared dependencies: the saved Δ values, charges and kernels (not a second simulation). Same-author recomputation is not independent replication.

## What this adds to 91

91's registered test failed on a biased linear extrapolation of the charges. Post hoc, the actual-strength charges matched within 1%. 92 froze that reading in advance on new, weaker strengths and passed it, with tighter agreement at weaker sources. The induced stiffness from the counted DK vacuum (90, DK sea only, without the scalar part of 90's mixture) therefore predicts the static, N-mediated attraction between independently calibrated planar sources, with no fitted coefficient, under both cell-rate rules. The rule sets the size: A's interaction is 1.965× G's at d = 16, against the kernel's 1.966.

**Next (Codex 91):** finite (localized) sources in 3D, to test the spatial law. Bound particles or knots as sources come after that.

## Codex review

[Review](../../review/EX-GC92_codex_review.md) (Codex, 2026-12-03). Verdict: accept the revised P4–P6 result and close the equal-defect planar benchmark.

- **Independent reconstruction.** Codex built the 32-plane stiffness matrix from the stored mode curvatures and solved for the isolated-defect field. It reproduced the worst errors exactly (G 0.695/0.499/0.260% energy, 0.745/0.518/0.267% force; A 0.569/0.422/0.235%, 0.644/0.452/0.241%). It also confirmed that the calibration file was committed before the pair results and is unchanged since. This shares archived inputs; it is not a second simulation.
- **Correction:** the effective force allowances run from 1.80% to 8.79%, not from 1.5% (marked above).
- **Accounting check:** the failure stands as a precision caveat. Rescoring the forces through the extensive-total route uses at most 42% of any point's allowance, so the primary verdict is unchanged. The floor is specific to this implementation and geometry.
- **Scope:**
  - The largest rate change in any relaxed run was 3.6e-4, so this tests the weak-field response to externally imposed defects.
  - The "force" is an energy difference for externally positioned defects, net of the fixed-N interaction. There is no acceleration measurement.
  - Planar sources excite only axial modes, so neither a 3D potential nor an inverse-square law can be inferred. The full kernel and its long-wave term are barely distinguished here (see Readings).

**Codex next experiment:** compact 3D sources, with the periodic geometry built into the forecast.
- One mass and one frozen cell rule.
- Calibrate each isolated source's 3D charge profile with the mean rate constrained, and predict the pair interaction by convolving the charges with the periodic Green function before any pair energy is evaluated. The planar axial kernel alone does not fix the 3D response. The periodic Poisson prediction with 90's stiffness is a separately declared long-distance comparator.
- Freeze several separations and more than one direction, plus a second box size or an explicit image correction. Choose source width smaller than separation, with images quantifiably small, before claiming inverse-square.
- Report the direct fixed-rate exchange and validate precision for the smaller 3D signals.

Mobile excitations or bound knots, with independent charges and inertial response, come after that.

## Limits

Planar static sources (a 1D Green function, not 1/r); static N; DK sea only (no scalars); mass-defect sources, not particles or knots; one mass (0.2); one box (32 × 32²); LNO at vertices assumed; G in lattice units; same code base and kernel as 91.

Platform: Linux x86_64, Python 3.13.18, numpy 2.5.3, scipy 1.18.1. CPU 1507 s (0.42 core-h), 97 relaxation jobs plus calibration.

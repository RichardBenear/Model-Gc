# EX-GC91 plan — does the Dirac–Kähler vacuum make two static sources attract as predicted?

2026-12-03 | EXPLORATORY | Claude | Planned 2026-12-03 14:00 UTC at the PI's request ("close 90 and write that plan"). **PI go-ahead 2026-12-03 14:03 UTC ("go ahead and run it").** Follows the Codex 90 review's next experiment. Our construction; not LaViolette's Model G and not Chain Theory.

## Question

90 measured the static stiffness of the firing rate N induced by the counted Dirac–Kähler (DK) vacuum. That predicts a coupling only once sources are specified. Here a source and a probe sit in the same DK sea. Each source's lapse charge is measured from its own energy, and the N-mediated interaction is then predicted with no fitted number. The prediction is compared with the interaction found by letting N relax exactly, with both sources present.

## Setup (frozen)

- **Matter and vacuum:** 90's primary rule G (geometric cell rates, √V D √V, mass m N_c(−1)^k), m = 0.2, vertex LNO subtraction. The vacuum is the DK sea alone; the three scalars are left out (they are 1.7% of 90's stiffness). This is stated, not hidden.
- **Box:** L_x = 32 periodic, transverse 32 × 32 (90's box, so 90's archived kernel applies exactly).
- **Sources: planar static mass defects.** A defect of strength δm at plane x₀ adds δm·N_c·(−1)^k to every cell anchored at x = x₀ (both τ_x = 0 and τ_x = 1). It is counted like the mass term, so it is matter under the same rule.
  - **Why planes:** with planar sources N depends on x only, and 90's block method (8L × 8L blocks per transverse momentum) stays exact and cheap. The interaction is then a 1D (planar) Green function, not 1/r. This tests the mechanism and its strength, not the inverse-square shape.
- **Source:** δm_s ∈ {0.4, 0.2, 0.1, 0.05} at x = 0. **Probe:** δm_p = 0.05 at x = d, with d ∈ {4, 6, 8, 10, 12, 14, 16}.
- **N** depends on x only, with its mean held fixed at 1.

## The prediction (computed in-run before any interaction energy, from inputs fixed here)

- **Charges.** For an isolated defect, q(x) = ∂E_ren/∂N_x at uniform N = 1 (exact Hellmann–Feynman: the trace of the occupied projector with ∂H/∂N_x, minus the vertex subtraction's derivative). LNO makes q vanish without a defect. The charge q_s(x) is measured for each δm_s at x = 0; the probe charge q_p(x) is measured separately at δm_p = 0.05.
- **Kernel.** 90's archived Π_ren(j) for rule G, m = 0.2, L = 32, j = 1..16 (with Π(L − j) = Π(j)). For planar N, E_ren ≈ ½ δN·A δN + q·δN, where A is circulant with eigenvalues L_⊥²Π(k).
- **Predicted N-mediated interaction** (the bilinear source–probe term after minimising over δN with the mean fixed):

  E_pred(d) = −(1/(L L_⊥²)) Σ_{k≠0} Re[q̂_s(k)* q̂_p(k)] / Π(k).

- **Long-wave version (reading):** the same expression with Π(k) → K_DK k̂², K_DK = 4.85851 (90).

## The measurement (independent of the kernel)

- **Exact energy.** For each configuration (none, source only, probe only, both), minimise the exact E_ren[N] = E_sea[N; defects] − L_⊥² Σ_x ε_DK(N_x) over N_x with Σ_x N_x = L.
- **Method.** Exact gradients (Hellmann–Feynman). The step is preconditioned by A⁻¹, which affects only convergence speed, not the converged minimum. Stop when the max-norm of the projected gradient is below 1e-10.
- **Interaction.** E_int(d) = E(both) − E(source) − E(probe) + E(none), with each term minimised.
- **Direct (non-gravitational) part.** The defects also interact through the sea at fixed uniform N (a short-range, gapped exchange). Its bilinear term, E_dir(d), uses the same four energies with N held at 1.
- **N-mediated part:** E_N(d) = E_int(d) − E_dir(d). Both parts are reported.
- **Weak-source limit.** For each d, fit E_N/δm_s linearly in δm_s over the four strengths. The intercept × δm_s is compared with E_pred, using the charges' own linear limit (q_s/δm_s extrapolated the same way).
- **Force:** F(d) = E_N(d + 1) − E_N(d) for d = 4..15. The probe is moved one site; a positive F means attraction.

## Predictions

| | Quantity | Prediction | Role |
|---|---|---|---|
| S1 | minimiser convergence: projected gradient | ≤ 1e-10, every run | the measurement is a true minimum |
| S2 | mean rate after minimising | 1 to 1e-13 | constraint held |
| S3 | symmetry E_N(d) = E_N(L − d) at d = 12 vs 20 (one extra pair) | 1e-9 relative | box geometry |
| S4 | charge linearity: q_s/δm_s at δm_s = 0.05 vs the linear-limit extrapolation | ≤ 2% | weak-source regime reached |
| **S5** | **extrapolated E_N(d) vs E_pred(d), d = 4..16** | **within 2% at every d** | **the vacuum stiffness predicts the N-mediated interaction** |
| **S6** | **sign: E_N(d) < 0 and F(d) > 0 for d = 4..15** | **attractive** | **like charges attract through N** |
| S7 | F(d) vs the kernel-predicted force | within 3% | one-site translation (Codex) |
| S8 | arithmetic rule A: charges and kernel recomputed under A (Π_A for j = 1..16 computed in-run *before* its interaction runs). Measured E_N,A/E_N,G at matched normalised charge vs the kernel ratio | within 2% | a sharper discriminator; long-wave ratio ≈ 1.93 (Codex) |

**Reading:** the long-wave (K only) prediction vs the full-kernel prediction at each d. It shows where the stiffness approximation alone suffices.

## Frozen interpretation

- **S5 and S6 hold:** the vacuum-induced stiffness quantitatively predicts an attractive N-mediated interaction between independently calibrated static sources, with no fitted coefficient. For this DK construction the induced coupling behaves as a gravitational coupling with G set by K_DK (planar geometry). The next step would be point sources in 3D, for the 1/r shape and Newton's constant in physical form, and then knots as sources.
- **S6 holds but S5 fails:** attraction is real but not given by the linear vacuum kernel. Diagnose with S4 (non-linear sources), the direct term's size, and the box.
- **S6 fails:** the measured interaction does not follow from the stiffness. The induced-gravity reading of 85–90 then fails for these sources.
- S8 reports whether the rule-dependence of G seen in 90 appears in an actual interaction.

## Budget

Each minimisation evaluates about 153 transverse classes of 256 × 256 Hermitian blocks with vectors (about 3 s per gradient) and needs about 5–15 preconditioned steps. Counting both rules (with the extra kernel scan for A): about 80 minimisations and 16 extra kernel modes. That is about 0.5–0.8 core-h in the cloud. **Cap 2 core-h**, with an in-run stop at 1.8 core-h of CPU.

## Limits

Planar static sources (1D Green function); static N; no N dynamics; DK sea only (no scalars); mass-defect sources, not particles or knots; one mass; one box. LNO at vertices assumed. G in lattice units.

# EX-GC77 — relaxed knot pairs and the h² step: does a moving bound body need exactly λ = 4?

2026-11-30 | EXPLORATORY | Claude | Written at the PI's request (2026-11-30 02:15 UTC, "ok, plan that"), after EX-GC76. PI go-ahead 2026-11-30 02:19 UTC ("yes, i can run it overnight"). Requested cap: 60 core-h on the PI's PC (expected about 42). Our construction; not LaViolette's Model G and not Chain Theory. The Skyrme knot is a reference matter model, not Model Gc.

## Why

76's registered estimator failed. The product-ansatz knots breathe in their fresh wells (charge swings of about 5%), and the full-window fit measured the breathing. On the early window, chosen post hoc, the pair gave R(4) = 1.005–1.008 and λ* = 4.13–4.18, near 75's lattice source-balance value 4.186.

**Mechanism relevance.** 75 showed that the lattice's coincidence weights make stress gravitate (lapse charge ∫(T⁰⁰ + Tⁱⁱ)). For a bound body, binding cancels the stress, leaving a lattice excess of order h². If the moving pair's R(4) − 1 follows the same h² law, then two things hold for bound bodies:
- the counting rule carries moving-body gravity too;
- λ = 4 is what the lattice requires, not a fit.

If it does not follow h², the shift sector is missing something even for bound bodies. This study is that test. It cannot say why the lattice counts by coincidences; that remains the open mechanism question.

## Setup (frozen; everything not listed is as in 76)

- **Spacings.** h = 0.2 and h = 0.15 (75's h = 0.15 rest knot; its C3 deviation is recorded there). Same physical box: matter half-width 11.6, field half-width 16, d = 9.2, u = 0.2, G = 0.01, λ = 4 and 3. dt = 0.05h.
- **77A, relaxation (new).** Before the clock starts, each pair is relaxed in its own self-consistent well by damped evolution.
  - The damping is −Γ(v + u∂ₓφ), projected on the sphere, with Γ = 2. It removes motion relative to rigid co-moving translation, so a moving pair relaxes to its co-moving stationary state and a rest pair (u = 0) to its static one.
  - The fields are re-solved self-consistently (76's residual iteration) every 0.5 time units.
  - Relaxation stops when the lower knot's in-well charge changes by less than 1e-4 (relative) over 1 time unit, or at t = 6.
  - Controls (κ = 0) are relaxed the same way, without fields, from the same product ansatz. Coupled and control start states therefore differ, by their wells only.
- **77B, the direct force at t = 0 (new, cheap).** For each relaxed pair, the exact dP_y/dt of the lower knot at t = 0 by a ±δt RK4 step (74A's method), coupled minus control. It gives R_0(4), R_0(3) and λ*_0 with no time window.
- **77C, evolution.** Each relaxed pair is evolved to T = 4, with records every 0.1. The control for each is its own relaxed κ = 0 state.
  - **Window rule (registered, does not use R):** for each run, the window ends at the first time the lower knot's in-well charge has moved more than 1% from its t = 0 value, or at T = 4, whichever comes first. The same window is applied to the coupled run and its control.
  - F₁ is the slope of a straight-line fit to ΔP_y over that window.
- **Runs per spacing.**
  - 77A: five relaxations (rest_c, rest_0, mov_c4, mov_c3, mov_0).
  - 77B: three t = 0 force pairs.
  - 77C: five evolutions.
- **Code.** `src/exgc77.py`, runner `src/run_exgc77.py` (written after the go-ahead; resumable). h = 0.2 runs first, then h = 0.15.

## Predictions (written before any 77 number)

| | Quantity | Prediction | Basis |
|---|---|---|---|
| P1 | 77C λ*, h = 0.2 | 4.186 ± 0.06 | 75's frozen source balance (76's registered P1, carried unchanged) |
| P2 | 77C R(4), h = 0.2 | 1.006–1.018 | 76's registered P2, carried unchanged (H_GR: 1.000 ± 0.004) |
| P3 | **h² step.** [R(4, h = 0.15) − 1] ÷ [R(4, h = 0.2) − 1], from 77C | 0.56 ± 0.15 | 75: the stress excess and 4/η − 4 both scale as h² (ratio 0.565, 0.56). H_GR-like behaviour (no lattice excess reaching the pair) leaves the ratio undefined, with both near 0; failure of the counting rule gives a ratio near 1 |
| P4 | 77B against 77C: \|R_0(4) − R(4)\| at each h | ≤ 0.003 | the pair in co-moving equilibrium; the t = 0 force and the early-time force should agree once breathing is gone |
| P5 | 77A relaxation: residual charge oscillation over the 77C window | ≤ 0.5% | the damping removes the breathing mode |

**Disclosure.** 76's post hoc early-window numbers (R(4) = 1.005–1.008) were seen before this plan. P1 and P2 are carried from 76 unchanged and were frozen before 76 ran. P3 to P5 are new. P3 is a ratio between spacings, and nothing has been measured at h = 0.15.

**Decision rule (reading).**
- If P3 passes and R(4, h = 0.2) − 1 ≥ 0.004: the pair's excess is the lattice's stress artefact, and the bound-body continuum limit is λ = 4.
- If R(4) is within 0.002 of 1 at both spacings: the pair is already GR-like at this resolution.
- If the ratio is above 0.85: the excess does not go away with h.

## Checks

- **C1.** The rest-state SHAs at both h, and 75's C1 kernel equality at both h.
- **C2.** Initial residuals below 1e-9 after each field re-solve.
- **C3.** Control energies are conserved to 1e-8 in 77C.
- **C4.** Upper and lower ΔP_y are equal and opposite to 1e-4.
- **C5.** 77B's ±δt estimate is stable (δt = 0.01 against 0.005) to 1e-6 relative.

## Recompute

- F₁ by an explicit design matrix on each registered window, with the window boundaries recomputed from the stored charge histories.
- R, the h² ratio and λ* rebuilt by a second script.
- 77B by a second difference scheme (two-sided δt against one-sided).

Shared with the main path: kernel, rest states, the relaxation code.

## Budget (PI's PC, timings from 76: about 1680 core-s per time unit for a coupled h = 0.2 pair at 3 workers)

| part | h = 0.2 | h = 0.15 (×3.2 per time unit; about 7 GB per coupled run) |
|---|---|---|
| 77A relaxation (5 runs, ≤ 6 time units each; matter steps cost about a control's 700 / 2200 core-s per unit) | ≤ 5.8 core-h (about 3 expected) | ≤ 18 (about 9 expected) |
| 77B | under 0.1 | under 0.3 |
| 77C (T = 4: 3 coupled, 2 controls) | about 6.5 | about 23 |

That is about 54 core-h at the upper end and about 42 expected.

**Cap 60 core-h.**
- **Workers.** 3 at h = 0.2. At h = 0.15 only 2 at a time, to stay under about 16 GB of RAM.
- **Wall time.** About 5 h for h = 0.2 and about 20 h for h = 0.15. The runner can stop between spacings.

## Deviations recorded before the run

- **D1.** At h = 0.15 the PC uses 26E2's rest knot (SHA-checked against `results/EX-GC26E2/static_B1.json`). 75's cloud rebuild is not on the PC. The two differ by 6e-4 in E₂ and E₄ (75's C3); the relaxation reshapes the knot in its well anyway.
- **D2.** At h = 0.15 the separation is 2 × round(4.6/0.15) × 0.15 = 9.3, not 9.2, because it must be a whole number of sites. The recorded d is used.
- **D3.** The cloud test showed relaxation costs about 750 core-s per time unit at h = 0.2, so 77A at the upper end is about 5 jobs × 6 × 750 s ≈ 6 core-h at h = 0.2 and about 20 at h = 0.15. The upper total is then about 57 core-h, still inside the cap.

## Not done

Other separations and orientations, B = 2 knots, and h = 0.1.

# EX-GC73 — is the low-stress shortfall physics or lattice? An independent weak-field prediction

2026-11-29 | EXPLORATORY | Claude | PI go-ahead 2026-11-29 15:53 UTC: "If your independent prediction can settle whether the shortfall is physics or lattice without the additional data point of 2, then you should go ahead and do the calculation." This is Codex's EX-GC72 review priority 1. Requested cap: 2 core-h (expected about 0.6). Our construction; not LaViolette's Model G and not Chain Theory.

## Question

At λ = 4, the lowest-stress pair (72, larger geometry, m = 1.2, Π = 0.018) gives R_E = 0.99225 (R_nom = 0.99329), short of the dust target 1 by 0.78%. Two readings:
- **Physics.** It is what weak-field gravity (the continuum limit of our equations) predicts for this exact observable: extended, overlapping, spreading packets, nominal (non-boosted) preparation, this separation, subtraction and fit window.
- **Lattice.** The continuum prediction is about 1, and the shortfall comes from the discretisation.

## Method (frozen)

One linear-response calculation, done twice with the same code (`src/exgc73.py`):
- **Weak field and quasi-static fields.** Linear in κ. Packet 2's fields solve the co-moving equations ((1 − V²)∂ₓ² + ∂ᵧ² + ∂_z²)φ = κq and (same operator)β = λκj, in free space (zero-padded FFT, padding 3n).
- **Force on packet 1.** dPy/dt = −Σ q₁ ∂ᵧφ₂ + Σ j₁ ∂ᵧβ₂, which is the cross term that survives the run's pair-minus-single subtraction at linear order.
- **Packets** evolve freely and exactly, mode by mode (positive- and negative-energy parts). The force is sampled every 0.5, Py(t) integrated, and F₁ taken by the run's estimator: the linear coefficient of a quadratic fit on the run's own record grid (dt 0.1, full window).
- **κ, positions, widths and k₀** are exactly the run's (67's `setup`). R_nom = F₁(0.2)/F₁(0)/√0.96, and R_E multiplies it by √0.96/√(1 − v_E²) with each version's own v_E. The shift part is computed per unit λ, so R(λ) and λ* come out directly.
- **LAT version:**
  - the run's lattice packets (lattice spinors and dispersion);
  - the lattice charge q = ∂H/∂N at N = 1 and link momentum P;
  - the lattice Laplacian symbol and central-difference ∂ᵧ.

  This tests whether the linear quasi-static framework reproduces the measured runs.
- **CONT version:**
  - continuum Dirac packets with the same Gaussian, centre, width and k₀, but continuum spinors and dispersion;
  - continuum densities q = T⁰⁰ + Tⁱⁱ = mψ†βψ + 2 Re ψ†α·(−i∇)ψ and j = T⁰ˣ = Re ψ†(−i∂ₓ)ψ;
  - the continuum kernel and spectral derivatives.

  This is the weak-field prediction of our continuum equations. 51 and 62 identified it with weak-field GR in this gauge at λ = 4 (lapse from T⁰⁰ + Tⁱⁱ, shift from 4 × T⁰ⁱ). That identification is an assumption here, carried from those studies.

What the method leaves out, in both versions:
- terms of order κ² (field nonlinearity, weights in the wells, back-reaction);
- field retardation beyond the co-moving solution (spreading makes the sources slowly time-dependent);
- the run's finite box boundaries.

The LAT gate below measures how much these matter.

## Gate and decision rule (written before any comparison is computed)

- **V (validation).** For f12 (larger geometry, m = 1.2), LAT's R_nom(4) and R_nom(3.7) must match the measured 0.99329 and 1.00592 within 0.0015 each. If V fails, the linear framework does not represent the run and the verdict is **inconclusive**.
- **Verdict (if V passes)**, on CONT R_E(4) for f12, against the measured 0.99225:
  - **Physics:** |R_CONT − 0.99225| ≤ 0.002.
  - **Lattice:** |R_CONT − 1| ≤ 0.002 and |R_CONT − 0.99225| ≥ 0.005.
  - **Inconclusive:** anything else. Then the next step is item 2 or the knot, as the PI said.
- **The same rule on R_nom** (measured 0.99329) is reported as a secondary result.

Readings (no gate):
- CONT and LAT λ*_E and λ*_nom for all seven packets (base m = 0.45, 0.6, 0.8, 1.0; larger geometry m = 0.4, 0.8, 1.2), against the measured crossings. This includes CONT's dust intercept from a line in Π.
- LAT against measured for every packet, as a measure of the size of the neglected terms.
- The time-window effect: the instantaneous t = 0 ratio against F₁.

## Checks

- **C1.** CONT rest force at t = 0 (f12) against the exact force between two overlapping Gaussian spheres (density std σ/√2): within 0.5%. It was run as a code test while writing this plan: padding 2n gives −6.3%, 3n −5.3% and 4n −5.1% against the point-mass force, and the overlap factor is 0.950. So at 3n it sits about 0.3% from the overlapping-sphere force.
- **C2.** Padding sensitivity: f12 CONT R at 4n against 3n, within 3e-4 (reported).
- **C3.** Force sampling: f12 CONT R at a 0.25 sample step against 0.5, within 2e-4 (reported).

## Recompute

R and λ* from the stored F₁ components by a second script. The decisive CONT f12 R_E(4) gets a second path: direct summation of the force over the analytic Fourier representation at t = 0 and t = T, checking the endpoints of the force history. Shared: packet builders and kernels.

## Budget

14 jobs (7 packets × 2 versions), each about 25 force samples × 2 speeds, on the cloud container. Expected about 0.6 core-h. Cap 2 core-h.

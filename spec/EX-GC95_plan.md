# EX-GC95 plan — two bound Skyrme knots attracting through the Dirac–Kähler vacuum

2026-12-03 | EXPLORATORY | Claude | Planned at the PI's request ("write the Skyrme knot plan for the next study", 20:42 UTC), following Codex's GC94 review ("move directly to knots"). **Not run; needs the PI's go-ahead and a cap decision (3 core-h requested).** Our construction; not LaViolette's Model G and not Chain Theory. The Skyrme knot is a reference matter model, not Model Gc.

## Question

GC92–94 showed that the counted Dirac–Kähler (DK) vacuum's response, combined with a source's separately measured charge, forecasts the N-mediated force between imposed mass defects. GC94 showed that a smooth source is attractive in every direction.

**Question:** Do the same two calibrations, made separately, forecast the pull between two **bound objects**? The calibrations are:
- one isolated, relaxed B = 1 Skyrme knot's lapse charge;
- the DK vacuum's response.

The test is the force between two knots with no coupling fitted to pair data. It covers:
- sign;
- absolute strength;
- dependence on separation;
- direction.

This is step 2 of the roadmap (two knots). It skips step 1 (the distance law for Gaussian sources), on Codex's updated recommendation.

## What this test can and cannot establish (stated before running)

- **The vacuum side is linear response, not re-measured.** A DK sea on the knot's grid (≥ 71³ sites) cannot be diagonalised. Its response enters as the quadratic kernel â(k). That kernel was validated against exact diagonalisation to 3e-9 at L = 8 and 10 (GC94 B1). It forecast exactly relaxed pair energies within 1.7% (GC93).
- **The 1/r² far field of the forecast is inherited, not discovered.** It comes from the DK kernel's measured small-k form, â ≈ K λ(k), together with a free-space (image-free) Green function. If the measured knot force follows the forecast at every separation, the knot side is confirmed: the force the knots actually feel matches their separately measured charge.
- **G is not predicted in knot units.** The DK sea fixes the stiffness K relative to its own energy unit. The knot is classical, with its own units. So one conversion factor ε (the sea's energy unit in knot units) must be declared; it is frozen below. Everything else is forecast from isolated calibrations.
- **Static knots only.** The DK-induced action has been derived only for static N (85–90), so this study uses rest knots and the lapse only. There is no shift, motion or field dynamics.

## Setup (frozen)

- **Knot.** 75's relaxed B = 1 rest knot at h = 0.2:
  - matter half-width 7;
  - SHA-checked file `local_raw/EX-GC75/rest_B1_h0.2_L7.npy`;
  - E = 1.20240.
- **Coupling to N (from 75).** The static energy in lapse N is E_s[N] = Σ h³(e₂ + N² e₄)/NORM, with gradient weights 1 and N².
  - Its derivative is the lapse charge: q(x) = ∂E_s/∂N(x) = 2N e₄ h³/NORM. This equals 75's ρ + 3p density.
  - The total is Q = 1.27939 at N = 1, so Q/E = 1.0640, the lattice stress excess measured in 75.
- **Vacuum (DK sea on the knot lattice).** The sea's lattice spacing is a = h: one counted DK cell complex per knot-grid vertex, rule G, m = 0.2 in lattice units, vertex LNO, as in 90–94.
  - The vacuum energy is ε · ½ Σ_xy δN_x a(x − y) δN_y, with a(x) the DK response column and δN = N − 1.
- **Declared conversion ε.** ε = h / (K_∞ κ₀), with κ₀ = 4π × 0.01 (75–81's coupling G_N = 0.01).
  - At long wavelength, the field equation then reads ∇²δN = κ₀ q / h³.
  - K_∞ is the DK small-k stiffness on the infinite lattice: 90's K_DK = 4.85851, checked in Stage 1.
  - Reason for this value: it makes the results directly comparable with 75–81. The induced field stays weak (|δN| ≲ 2%).
  - Second strength: κ₀/2. Forecast and measured force are linear in κ at leading order, so the pair of strengths isolates the nonlinear residual (as in 92 and 93).
- **Green function.** G_DK = A⁻¹ on the infinite lattice:
  - (1/K_∞) × the infinite-lattice Poisson Green function, plus a short-range DK correction δG = ifft[1/â(k) − 1/(K_∞ λ(k))];
  - δG is taken from GC94's L = 32 kernel; the L = 24 kernel bounds its truncation (Stage 1 check S1b);
  - convolutions are free-space (zero-padded FFT), so there are **no periodic images**.
- **Pairs.** Two identical rest knots (same isospin orientation), product ansatz as in 77/78, centred at ±d/2:
  - **axis** (along y): d = 6, 8, 10, 12, 16, 20 (knot centres at ±j h, j = 15, 20, 25, 30, 40, 50);
  - **face diagonal**, centres at ±(j, j, 0)h: d = 8.49, 11.31, 15.84 (j = 15, 20, 28);
  - the matter box is cubic with half-width (largest |centre coordinate|) + 7.
- **Strengths.** κ₀ at every pair; κ₀/2 on the axis at d = 6, 10, 16.

## Stage 1: calibration, frozen and pushed before any pair job

- **S1a, knot charge.**
  - q(x) analytically, plus central finite differences of E_s at 8 sites, h_N = 1e-4: must agree to ≤ 1e-6 relative. (Pre-plan check at 4 sites: ≤ 1e-9.)
  - **Actual-strength charge q_κ** (as GC93's C2): solve the isolated knot's own field to residual ≤ 1e-10 and record q_κ = 2N e₄ h³/NORM and Q_κ, for κ₀ and κ₀/2.
- **S1b, vacuum.**
  - K_∞ from â(k)/λ(k) at the smallest grid k of the L = 24 and 32 kernels, extrapolated; it must agree with 90's 4.85851 to 1e-3. If it does not, ε uses the S1b value and this is recorded.
  - δG from L = 32 vs L = 24: the change in every forecast force must be ≤ 1e-3 relative.
  - The Poisson part from a direct L = 256 periodic solve with the image correction: ≤ 1e-5 relative at |x| ≤ 30 h.
- **S1c, forecasts** (frozen):
  - F_pred(d) = −[E_pred(d + s) − E_pred(d − s)]/(2s), moving one knot by one grid step along its ray (s = h on the axis, s = √2 h on the face diagonal), where E_pred(d) = −q_κ,1 · G_DK · q_κ,2 / ε.
  - Also recorded:
    - the N = 1 (weak-limit) charge forecast;
    - the monopole forecast F_mono = κ Q_κ²/(4π d²) (lattice Green function version);
    - the Poisson-only forecast (δG = 0).
- **S1d, window.** The scored distance-law points are those where |F_pred/F_mono − 1| ≤ 1%. They are listed in the calibration record. (Expected: every d ≥ 6, since the knot's charge is compact and nearly spherical. If not, the record says so before any pair job.)
- **S1e, floor.** Two runs of the full pair measurement on the same state (d = 10, κ₀) with the sums done in reversed order:
  - ε_F = 3 × the largest spread, or 1e-13 if the spread is 0.

## Stage 2: measurement (GC78's identical-matter control)

For each pair configuration:
1. Build the product-ansatz state. Matter is fixed and v = 0.
2. **Fields on.** Solve the self-consistent static N from both knots: ε A δN = −q(N), with q(N) = 2N e₄ h³/NORM. Use fixed-point iteration with the free-space Green function, to residual ≤ 1e-10.
3. **The force on the lower knot** is the t = 0 rate of change of its half-box momentum along the ray. It comes from one RK4 step forward and one backward (77B), with N held static (the DK action has no N dynamics), at δt = 0.01 and 0.005.
   - Half-box: y < 0 for the axis; x + y < 0 for the face diagonal, with sites on the plane weighted ½, momentum projected on (1,1,0)/√2.
4. **Fields off.** The same matter arrays (SHA asserted unchanged) with N = 1.
5. **F_grav = F_on − F_off.** The Skyrme push, 2.3–2.8× the pull in 78, cancels exactly.
6. **Self-force control:** one knot alone at the lower position, axis d = 10 box, both strengths.

Restart support and records as in 93. In-run CPU stop at 2.7 core-h.

## Predictions (scored)

The tolerance at a point is r·|F_pred| + a·max|F_pred| + 3ε_F. The maximum runs over that strength's scored points.

| | Quantity | Prediction | Role |
|---|---|---|---|
| P1 | S1a–S1b checks | as listed | calibrations correct |
| P2 | field residual ≤ 1e-10; δt agreement of F_grav ≤ 1e-3; matter SHA identical on/off; self-force ≤ 0.5% of the smallest scored \|F_pred\| | holds | measurement clean |
| **P3** | **F_grav vs F_pred (actual-strength charges), every pair, both strengths** | **within tol, r = 2%, a = 0.3%** | **isolated knot charge + DK vacuum response forecast the bound pair's pull, no fit** |
| **P4** | **sign at every pair, three labels as in 92/93** | **resolved attractive everywhere** | **bound knots attract through the induced field** |
| **P5** | **inverse-square in the S1d window: 4π d² F_grav/(κ Q_κ²) constant to ±2% across d; axis and face diagonal at matched d (linear interpolation in d² F) within 2%** | **holds** | **the pull falls as 1/d² with the strength set by the isolated knot's charge** |
| P6 | residual ρ = F_grav/F_pred − 1 at d = 6, 10, 16: ratio ρ(κ₀/2)/ρ(κ₀) | 0.3–0.7 where both \|ρ\| > 10·3ε_F/\|F_pred\| and share a sign; otherwise inconclusive | residual is the mutual-field (higher-order) effect |

Forecast of the residual (stated now): with actual-strength charges, the remaining miss comes from each knot's charge reduction in the *other* knot's field. That is about 2 δN_other ≈ 2κQ/(4πd), or −0.4% at d = 6 and −0.1% at d = 20 for κ₀. With N = 1 charges the miss would be about −3% (each knot's own field), which is why P3 uses q_κ.

**Control gating** (as in 92/93):
- a P1 failure invalidates P3–P6;
- a P2 δt or SHA failure invalidates that point;
- a self-force failure invalidates P3/P5 amplitudes, but the signs are kept.

Excluded points are listed.

## Readings (not scored)

- The **N = 1 charge forecast** vs measurement (expected about −3%), showing the self-field effect.
- **Full DK kernel vs Poisson-only.** Expected ≤ 1e-4 at d ≥ 6, showing that the vacuum's short-range structure doesn't matter for compact knots at these separations.
- **Comparison with GC78** (same knot and κ₀, but a postulated wave-equation field in a walled box): 78's rest pull was 0.944 of Newton at d = 9.2. Here, d = 8 and 10 give the image-free value.
- **The force in mass units:** 4π d² F/(κ E²) = (Q_κ/E)². The lattice stress excess Q/E = 1.064 at h = 0.2 makes the pull about 13% stronger than Newton with E. In 75 this fell as h², and it is expected to vanish in the continuum.
- **h = 0.15 at axis d = 10, κ₀** (ε ∝ h, so κ stays fixed): F_grav/F_pred and Q/E (75: 1.0362). The DK sea's mass then becomes m/a = 1.33 knot units instead of 1.0. This is a reading only, because one spacing change also moves the vacuum's own length scale.

## Frozen interpretation

- **P3–P5 pass:** two bound objects attract through the induced DK vacuum field.
  - The sign, the absolute strength (given the one declared unit conversion) and the 1/d² dependence along two directions are all forecast from one knot's separately measured charge and the separately calculated vacuum response, with nothing fitted to pair data.
  - This is the roadmap milestone for the static case. Next would be the equivalence-principle step (response/inertia of relaxed vs excited knots, linking to 82–84), then moving knots (which needs time-dependent N).
- **P4 passes, P3 or P5 fails:** the knots attract, but the knot side of the forecast misses. Diagnose with:
  - P6;
  - the N = 1 vs actual-strength charge readings;
  - the self-force control;
  - a check of the lattice consistency between the force stencil (`accel75`) and the charge (`dens75`).
- **P4 fails:** bound knots do not attract through this vacuum, despite positive charge and stiffness. That would point to a sign error in the coupling or to the force measurement, not to physics, and would be investigated before any claim.

## Budget

Pre-plan timing on the cloud (one core): at the largest box (n = 171, d = 20),
- one force-stencil call takes 4.0 s;
- one charge/energy call takes 2.4 s.

Per configuration:
- a field solve is about 10 fixed-point iterations with 342³ zero-padded FFTs;
- the forces take 2 strengths of δt × (on, off) × 2 RK4 steps × 4 stencil calls.

That is about 1–4 min per configuration solo. There are 16 pair configurations, 2 self-force controls, 1 floor pair and 1 h = 0.15 reading, so about 0.8–1.2 core-h solo. With GC84's measured slowdown under parallel load (about 1.7×), that becomes about 1.4–2.0 core-h.

- **Cap 3 core-h (above the 2 core-h default; the PI's decision),** with an in-run stop at 2.7.
- Run with 2 workers so that the slowdown stays modest.
- Memory is about 2 GB per worker.

## Checks already run (pre-plan; no pair computed)

- 75's h = 0.2 rest knot loads with its recorded SHA; E = 1.202402, Q = 1.279391 (Q/E = 1.0640).
- q = ∂E_s/∂N: the analytic density equals 2e₄ exactly. Central finite differences at 4 sites (centre, 3h off axis, a generic site, 8h off axis) agree to ≤ 1e-9 relative.
- Timing as above.

## Limits

- Static rest knots, lapse only (no shift, no motion, no N dynamics).
- Linear-response (quadratic) DK vacuum with a = h and one declared unit conversion.
- One knot type (B = 1, one orientation).
- One spacing scored (h = 0.2).
- Unrelaxed product-ansatz pairs at t = 0, as in 78.
- The force is the t = 0 change of half-box momentum.
- G is set by the declared ε, not predicted.

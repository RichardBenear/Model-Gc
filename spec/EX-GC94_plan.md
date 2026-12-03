# EX-GC94 plan — can a smoother mass source act as a single gravitational charge? (screen first)

2026-12-03 | EXPLORATORY | Claude | Planned 2026-12-03 at the PI's request ("go ahead with the next plan"). **PI go-ahead for Stage A only, 2026-12-03 17:48 UTC ("proceed with the stage A"). Stage B needs its own go-ahead.** **PI CLOSED 2026-12-03 20:40 UTC (Stage A only; Stage B not triggered or run).** Follows the Codex 93 review's next test and the roadmap the PI relayed from Codex (2026-12-03 17:34 UTC). Our construction; not LaViolette's Model G and not Chain Theory.

## Question

In 93 the vacuum response correctly forecast a complicated 3D interaction between two point mass defects. The force was not an attraction set by one charge per body, though. The defect's lapse charge is a sign-alternating cell pattern whose net charge is only about 2% of Σ|q|.

**Question:** Does a smoother, extended mass source (the same counted mass term, spread over neighbouring cells) produce a charge dominated by its net value? If it does, in what range of separations and box sizes does its pull match that of a single point with the same net charge, attractive in every direction?

Per the roadmap, a "yes" leads to the distance-law test and then to knots. A "no", or a window only in boxes we cannot yet solve exactly, is reported as such.

## Design in one line

**Stage A** (cheap, the main deliverable): a momentum-space linear-response screen, benchmarked against 93's exact results, that maps where (if anywhere) a monopole-dominated window exists. **Stage B** (conditional): exact pair relaxations, only if Stage A finds a window in a box we can diagonalise (L ≤ 10).

## Setup (frozen)

- **Sea:** 93's 3D counted DK field. Rule G, m = 0.2, vertex LNO, DK sea only.
- **Sources.** Each source adds δm_c = δ·w_c to the mass term of cell c (counted as δm_c N_c (−1)^k, exactly like 91–93).
  - The weights follow each cell's centroid c̄ (vertex + τ/2): w_c = 8·g_σ(c̄ − x₀) / Σ_c' g_σ(c̄' − x₀), with g_σ Gaussian of width σ.
  - The total added mass is therefore 8δ, the same as 93's bare defect.
  - The centroid set is symmetric under the full cubic group about a vertex, so each source is cubic-symmetric.
  - Widths: σ ∈ {0.5, 0.75, 1.0, 1.5, 2.0}. The bare 93 defect is the control (σ = 0).
- **Boxes for the screen:** L ∈ {8, 10, 16, 24, 32}.

## Stage A: linear-response screen

### A1. Engine

A uniform sea at N = 1 is translation-invariant, with 8 cells per unit cell. Its Bloch Hamiltonian H(p) is 8 × 8, taken from the same cell rules as `exgc93_sea`.

Two second-order response functions follow from exact perturbation theory over the filled bands:
- the **vacuum kernel** â(q) = ∂²E_ren/∂N∂N at wave vector q. It includes the explicit second-derivative term and the LNO term.
- the **mixed source response** χ̂_τ(q) = ∂²E/∂N ∂m_τ for each of the 8 cell types τ. A source's first-order charge is then q̂(q) = Σ_τ χ̂_τ(q) ŝ_τ(q).

Cubic symmetry reduces the work to 165 / 455 / 969 wave-vector classes at L = 16 / 24 / 32. The code is new: `src/exgc94_lr.py`.

### A2. Benchmarks (gate for Stage A; computed before any screen result)

| | Check | Requirement |
|---|---|---|
| B1 | â(q) vs 93's exact response columns (Fourier transformed), L = 8 and 10 | max relative difference ≤ 1e-6 |
| B2 | first-order charge of 93's bare defect at L = 8: engine vs full-diagonalisation ±h Richardson (h = 1e-3, 5e-4, 2.5e-4; computed in-run) | max \|Δq\| / max \|q\| ≤ 1e-6 |
| B3 | total (summed) first-order charge of the bare defect's first-order charge vs the exact weak limit −4⟨m³/(λ + m²)^{3/2}⟩ (−0.011887 at L = 8; −0.0083715 at L = 10) | 1e-8 relative |
| B4 | Gaussian source σ = 1 at L = 8: engine charge vs full-diagonalisation ±h charge | max \|Δq\| / max \|q\| ≤ 1e-6 |

If any benchmark fails, Stage A stops and reports.

### A3. Screen (all linear order in δ, no pair energies)

For each (σ, L), compute the source's first-order charge profile q(x) and its net charge Q. Then compute four one-site force forecasts along axis, face-diagonal and body-diagonal rays. Each force is the energy difference per step, divided by the step length (1, √2, √3):

| Forecast | Charge | Kernel |
|---|---|---|
| F_PK | measured profile | full periodic kernel â |
| F_MK | monopole Q at one vertex | full periodic kernel â |
| F_PP | measured profile | periodic Poisson, K k̂² (with this box's small-k slope K) |
| F_MP | monopole | periodic Poisson |

**Window criteria (frozen).** A step at centre distance r qualifies if all of the following hold.
- **W1, monopole dominance:** |F_PK/F_MK − 1| ≤ 2%.
- **W2, direction independence:** at matched r (linear interpolation along each ray), the three directions' F_PK agree within 2%.
- **W3, images small:** the periodic Poisson monopole force differs from the infinite-lattice Poisson monopole force by ≤ 5%. The infinite-lattice reference is computed in an L = 256 Poisson box, where the cost is trivial.
- **W4, attraction:** F_PK > 0 in all three directions.
- **W5, resolvable:** for Stage B only (L ≤ 10). There must be a strength δ ≤ 0.1 for which the predicted |F| ≥ 30 ε_F, using 93's measured floors (ε_F = 4.2e-10 at L = 8; 5.6e-10 at L = 10). F scales as δ².

A **window** is at least 3 consecutive qualifying steps along each of the three directions in one (σ, L).

**Readings (not scored):**
- Q/δ vs σ;
- the fraction |Q|/Σ|q|;
- the size of the residual pattern;
- the full-kernel vs Poisson difference (F_PK vs F_PP);
- F·r² along each ray, which shows how far inverse-square holds out to the box.

### A4. Forecasts for the screen (made now, before running)

- **S1.** Smoothing raises |Q|/Σ|q| monotonically with σ. I expect it to exceed 50% by σ = 1.5, since a Gaussian of width ≥ 1 suppresses the zone-corner modes that carry the alternating pattern.
- **S2.** The bare defect (σ = 0) has no window in any box, consistent with 93.
- **S3.** I expect **no window at L ≤ 10** for any σ, because the source width and the image error leave too little room. I expect a window at L = 24 or 32 for σ ≥ 1. This is a guess, scored only as a right/wrong forecast.

## Stage B: exact pair runs (conditional, frozen trigger)

- **Trigger.** Stage A finds a window at L ≤ 10 for some σ that also meets W5. If several qualify, take the smallest σ, then the smallest L.
- **Protocol.** 93's protocol carried over unchanged:
  - calibration record frozen and pushed before any pair job;
  - exact HF minimisation over all vertices;
  - Δ differences.
- **Runs.** Two strengths, δ and δ/2, with δ from W5. Separations: the window's steps along all three rays, plus 93's exchange control. The bare defect at the same strengths is run as the control.
- **Scored:**
  - E_N and F vs the profile forecast, within 2% / 3% + 0.3% / 0.5% of the maximum + ε (93's P4/P5);
  - attraction at every window step (three labels);
  - F vs the monopole forecast within W1's 2%;
  - controls as in 93 (P1–P3, P7).
- **If not triggered**, Stage B does not run. The study reports where the window lies (if anywhere). The next step is then a separately planned exact solver for that box size, benchmarked against 93's L = 8 and 10, with a quantified truncation error on the connected force (Codex).

## Frozen interpretation

- **Window found and Stage B confirms it:** a compact, smoothed mass source in the counted DK vacuum acts as a single gravitational charge, attractive in every direction, with its strength fixed by the separately measured net charge and the vacuum kernel. Next is the distance-law test (roadmap step 1).
- **Window found only at L > 10:** monopole dominance is predicted by the validated linear response, but not yet measured exactly. Report the window. The next step is the large-box solver.
- **No window for any σ ≤ 2 at L ≤ 32:** smoothing does not produce a monopole-dominated source within these sizes. Report it. The source construction itself (not the vacuum) then needs rethinking before the knot step.

## Budget

- Stage A:
  - benchmarks B2 and B4 need 12 full-diagonalisation gradients at L = 8, about 5 s each solo, about 20 s under load;
  - the engine at L = 32 needs about 3e10 flops per width set.
  - Estimate 0.2–0.4 core-h.
- Stage B, if triggered: about 1.0 core-h at L = 8, about 2.5 core-h at L = 10. These figures are measured from 93 under parallel load.
- **Cap 2 core-h,** with an in-run stop at 1.8.
  - If Stage B is triggered at L = 10, it would exceed the cap. I would stop after Stage A and ask the PI for a cap decision before any pair job.

## Limits

Static N; DK sea only; rule G; m = 0.2; Gaussian-smoothed mass defects are imposed sources, not particles or knots. Stage A is linear response, validated against exact results at L ≤ 10 (92: ≤ 0.75%; 93: ≤ 1.7%), not exact at larger L. The force is an energy difference, not an acceleration. G is in lattice units.

## Implementation notes (written 2026-12-03 before any screen result; benchmarks B1, B2, B4 had been run once as development checks)

Development checks of `src/exgc94_lr.py` before this note: B1 max relative difference 2.3e-9 (L = 8) and 2.9e-9 (L = 10); B2 5.8e-10; B4 7.2e-8 (same ±h runs as the registered benchmark; the driver repeats them in-run). The cubic-symmetry fill of P̂_τ (signed permutations with the reflected-cell anchor shift) reproduces the full-grid P̂_τ at L = 8 to 4e-16, so every source, including the bare defect (which is not cubic-symmetric about a vertex), is evaluated from class representatives.

Things the plan left open, fixed now:
- **Units.** All energies and forces are per δ² (linear order). E(r) = −(1/L³) Σ_{k≠0} |q̂(k)|² cos(k·r)/â(k) (probe = translated copy of the source); monopole: |q̂|² → Q² with Q = q̂(0); Poisson: â → K_box λ(k), K_box = â(2π/L,0,0)/λ(2π/L,0,0) as in 93.
- **Steps.** On ray u ∈ {(1,0,0), (1,1,0), (1,1,1)}, steps s → s + 1 for s = 1 … L/2 − 1, at mid-distance r = (s + ½)|u|. F = [E((s+1)u) − E(su)]/|u|; F > 0 is attraction.
- **W2.** For a step on one ray at mid-distance r, the other two rays' F_PK are linearly interpolated in r between their own step mid-points. The step qualifies only if r lies inside both other rays' mid-point ranges and |F_other/F_this − 1| ≤ 2% for both.
- **W3.** Periodic F_MP vs the same step in an L = 256 periodic Poisson box (same K; the ratio is independent of K and Q).
- **W4.** F_PK > 0 on the step's own ray (W2 then carries the sign to the other two).
- **W5** (L ≤ 10 only). The undivided step energy difference at δ = 0.1, 0.01·|ΔE_PK|, is ≥ 30 ε_F.
- **Window.** On each of the three rays, a run of ≥ 3 consecutive steps each meeting W1–W4 (plus W5 at L ≤ 10).

**Consequence noticed before running (stated so it is not discovered after):** with W2 as frozen, the rays overlap in r only between the body diagonal's first mid-point (1.5√3 = 2.60) and the axis's last (L/2 − ½). At L = 8 that admits one axis step and at L = 10 two, so a window (3 consecutive axis steps) is **impossible at L ≤ 10 by construction**. Stage B therefore cannot trigger from this screen, and forecast S3's "no window at L ≤ 10" is not informative. W1, W3 and W4 at L ≤ 10 are still reported, as readings.

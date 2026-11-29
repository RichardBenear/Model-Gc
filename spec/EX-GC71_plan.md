# EX-GC71 — is the λ offset the packets' own stress? A GR target for free wave packets

2026-11-29 | EXPLORATORY | Claude | **Plan only; not run.** Written at the PI's request (2026-11-29 03:49 UTC, "ok, write the plan for that"), after EX-GC70. The run waits for the PI's go-ahead. Requested cap: 2 core-h (expected about 0.5). Our construction; not LaViolette's Model G and not Chain Theory.

## Why, and what changed while writing this plan

After 70 I proposed deriving the lapse and shift sources from one counting rule for a moving body. Writing that rule down showed that the lattice already does this, and that the comparison target may be the problem instead.

- **The lapse source is already GR's.** The lapse charge q = ∂H_m/∂N "counts each hop twice". That is because the bond weight N_xN_y is one factor of the lapse times one factor of the spatial metric (1/A = N). The second count is the body's stress: Σq = ∫(T⁰⁰ + Tⁱⁱ), which is GR's active mass (ρ + 3p, Tolman). The continuum value of this charge for our moving Gaussian (V = 0.2, σ = 5, m = 0.6), with E + k²/E per mode, is Q/E = 1.166. The lattice value measured in 69 is 1.163.
- **The shift source is already GR's too.** For a free packet, P ≈ Σk = E v.
- **The R = 1 target assumes dust.** R = 1 is the co-moving pair result for bound bodies or dust, where J(1 + v²) = Qv. A free Gaussian packet has internal momentum spread, hence stress, and its integrated T^μν is not a boosted point mass (the von Laue point for unbound systems). So GR itself does not predict R = 1 for our packets.
- **Applying 69's relation to GR.** 69 found that the pair needs λ* = 4/η, with η = J(1 + v²)/(Qv). Using the same source-balance relation, GR's own λ* for these packets is λ*_GR = 4/η_c. Here η_c is computed from the packet's momentum distribution with the continuum dispersion; it is the GR value, not a lattice fit.

**Post hoc comparison with existing records** (computed while writing this plan; not scored):

| Packets | λ*_GR | lattice λ* | difference |
|---|---|---|---|
| σ = 4, 5, 6.5 (69) | 4.727, 4.505, 4.318 | 4.484, 4.278, 4.095 | 0.243, 0.227, 0.223 |
| V = 0.1, 0.2, 0.3 (68) | 4.539, 4.505, 4.449 | 4.36, 4.28, 4.22 | 0.18, 0.23, 0.23 |
| fine lattice (68) | 4.505 | 4.316 | 0.19 |

The width and speed dependence of λ*, which 69 could not explain (P4 failed), matches GR's stress effect. What is left is a roughly constant lattice offset of about 0.23. If this holds, λ = 4 is not exceeded because of a source mismatch. The lattice reaches GR's own answer for these packets at λ ≈ 3.77, which is a shift response about 6% stronger than GR's.

This partly revises 69's reading ("4.26 is a mismatch between the two source rules"). The mismatch is present in GR for free packets, and the lattice's lapse charge reproduces the GR stress term. The revision is stated as a hypothesis here and is tested below. It is not a re-score of 69.

**Mechanism relevance.** If it holds, the "hop counted twice" of the coincidence weight is the lattice mechanism of pressure gravitating (ρ + 3p), with nothing added. The λ question then reduces to one constant offset in the shift response.

## Hypotheses

- **H_stress.** λ*_lat = λ*_GR − δ, with δ constant. The frozen value is δ = 0.231, the mean of the three width rows.
- **H_size.** The width dependence in 69 comes from packet size or overlap at separation 14 (69's C3 depth check failed at σ = 6.5). Then a mass change at fixed σ leaves λ* near 4.28.

A mass scan at fixed width separates the two. It changes the stress (Π) without changing size or overlap.

## Setup (frozen)

- As in 66–70: n = 49, σ = 5, separation 14, T = 8, dt = 0.1, κ₀/2 (κ normalised by each mass's own rest charge), V = 0.2 nominal, PN2 rule (source N_xN_{x+a} P, coupling −β·P), 67's `run_pair` and F₁ estimator.
- Only m changes. Code: `src/exgc71.py`.

## Parts

- **71A, statics.** λ*_GR (`lam_GR`, k-space, continuum dispersion) and the lattice stress fraction Π = Σq/E − 1 at rest, for σ = 4, 5, 6.5 at m = 0.6, and for m = 0.45, 0.8, 1.0 at σ = 5. These were computed as a code test while writing this plan; the values in the predictions come from it. They are re-run and committed with the run.
- **71B, held-out mass scan.** For each of m = 0.45, 0.8 and 1.0: a rest pair (V = 0), λ = 4 at V = 0.2, and λ = 4.26 at V = 0.2. λ* = 4 + (R(4) − 1)/|slope| uses each mass's own slope. That makes 9 pair jobs.

## Predictions (pair results not yet seen)

| | m | Π (lattice) | λ*_GR | Predicted lattice λ* (H_stress) | H_size |
|---|---|---|---|---|---|
| P1 | 0.45 | 0.214 | 4.804 | 4.573 ± 0.06 | ≈ 4.28 |
| P2 | 0.8 | 0.082 | 4.304 | 4.073 ± 0.06 | ≈ 4.28 |
| P3 | 1.0 | 0.055 | 4.201 | 3.970 ± 0.06 | ≈ 4.28 |

P4 is the λ-slope at each mass: within 15% of σ = 5's −0.0281. The basis is that the shift response is set by κ, which is normalised per mass. If it fails, λ* is also reported with the σ = 5 slope.

Readings:
- **δ across masses.** The spread in δ = λ*_GR − λ*_lat over the three masses: constant (spread < 0.08) or not.
- **R against GR at λ = 4.** R_lat(4) − R_GR(4), with R_GR(4) = 1 + |slope|(λ*_GR − 4). Under H_stress this is −|slope| δ ≈ −0.0065 at every mass.
- **Size of δ.** δ = 0.23 means the lattice matches GR at λ ≈ 3.77. It is compared with 68's γ_E normalisation shift (−0.13 to −0.15) and with 65's λ* = 3.91 for the P rule.

## Checks

- **C1.** Each mass's rest pair has the same field depth at the midpoint as m = 0.6, to 2% (the κ normalisation).
- **C2.** The nominal packet's centre-of-energy velocity v_E in flat N is reported at each mass. λ*_GR uses the same packet as the run.
- **C3.** λ*_GR has converged in the k grid (nk = 121 against 161, to 0.005).

## Recompute

F₁ by an explicit design matrix (full window and t ≥ 2) for every R, slope and λ*. λ*_GR by a second path: a radial 1D quadrature of the Gaussian in |k − k0| with angle integration, not the 3D sum. Shared: builders, evolve, `run_pair`.

## Budget

9 pair jobs × about 190 s = 1700 s; statics under 60 s. Total about 0.5 core-h. Cap 2 core-h.

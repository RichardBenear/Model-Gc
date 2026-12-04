# EX-GC105 — where does the shear instability come from? (results)

2026-12-04 | EXPLORATORY | Claude | [Plan](../../spec/EX-GC105_plan.md) (with pre-production implementation notes). PI go-ahead 16:45 UTC ("go ahead and run it"), cap 1 core-h. Used about 0.3 core-h: 0.22 production, plus development, checks and recompute. Cloud, Linux, Python 3.13, numpy 2.x. Our construction; not LaViolette's Model G and not Chain Theory. **PI CLOSED 2026-12-04 17:13 UTC.**

## Result in one paragraph

All four scored predictions pass. GC104's unstable shear is real, and it comes from GC104's Hodge rule, not from the counted vacuum as such.
- **The negative stiffness is real (S2).** Computed directly in the long-wave limit, with no box fits, the frozen rule F still gives the × shear along [100] a negative stiffness: −0.0164 and −0.0166 at m = 0.2 and 0.5, within 0.6% of GC104's box-fit values.
- **Both parts of the response contribute.** About two thirds comes from the contact (second-variation) term and one third from the matter-pair term.
- **A consistent Hodge rule removes it (S3).** The standard finite-element (Whitney / Galerkin) mass matrix W gives positive stiffness and positive inertia to both polarisations at both masses, with no growing mode. The × contact term flips sign to +0.11, and its pair term nearly vanishes.
- **W keeps the flat light cone (S4).** Its long-wave massless speed is 1.0000 along [100] and [111].
- **But W makes the tensor waves even faster.** Along [100] they travel at about 4.3–4.8 c, against F's 2.8 c, and their stiffness/inertia ratio is still far from GR's. The remaining problem is no longer stability; it is that the space-only counted sea does not tie the time stiffness of the metric to its space stiffness.

## Scores

| | Prediction | Measured | Verdict |
|---|---|---|---|
| S1 | (a) Stage 2 F = GC104 Bloch at L = 16 ≤ 1e-7; (b) contact + pair = total-energy difference ≤ 1e-6; (c) W positive definite, M_W(0) = 1; (d) Stage 1 L_p 48 → 64 ≤ 1e-3 | (a) 1.1e-8; (b) 7.9e-7; (c) flat minimum eigenvalue 1/27, curved 0.24, \|M_W(0) − 1\| 2e-16; (d) 6e-6 | **pass** |
| S2 | F, small-q limit: K×× < 0 along [100], within 5% of GC104 | −0.01643 / −0.01662 against −0.01633 / −0.01659 (0.58%, 0.20%) | **pass** |
| S3 | W: K and κ > 0 for + and × along [100], both masses; no growing root at j = 1 | K₊₊ 0.397 / 0.393, K×× 0.117 / 0.115; κ₊₊ 0.0175 / 0.0167, κ×× 0.0064 / 0.0058; no growing root | **pass** |
| S4 | W flat massless speed 1.00 ± 0.01 along [100], [111] | 1.0000 (to 1e-7) for both | **pass** |

**Separate recompute.** Rule W on the whole 4³ lattice in real space (dense M_W built cube by cube from Gauss-quadrature integrals of the hat functions, not from the 1/3, 1/6, 1/2 table), exact square roots, and a 5-point energy difference, against the Stage 2 block route at the same size. Agreement is ≤ 3e-9 for both polarisations at j = 0 and 1. `results/EX-GC105/EX-GC105_recompute.json`.

## Numbers

**Stage 1 (rule F, long-wave limit, L_p = 64).** K is split into contact and pair parts; κ(0) is the uniform inertia.

| m | direction, tensor | K | contact | pair | κ(0) |
|---|---|---|---|---|---|
| 0.2 | [100] + | 0.2069 | 0.1487 | 0.0583 | 0.0270 |
| 0.2 | [100] × | −0.0164 | −0.0111 | −0.0053 | 0.0047 |
| 0.2 | [111] + and × | 0.0405 | 0.0266 | 0.0139 | 0.0122 |
| 0.5 | [100] + | 0.2026 | 0.1459 | 0.0567 | 0.0255 |
| 0.5 | [100] × | −0.0166 | −0.0108 | −0.0058 | 0.0042 |
| 0.5 | [111] + and × | 0.0395 | 0.0262 | 0.0134 | 0.0113 |

The [111] stiffness is 5 times smaller than [100]'s + in the long-wave limit too, so GC104's anisotropy is not a fit artefact. Along [111] the two polarisations are equal by the three-fold symmetry. Speeds from these: [100] + 2.77–2.82, [111] 1.82–1.87.

**Stage 2 (axial [100], L = 16, block route).**

| rule, m | K₊₊ (contact / pair) | K×× (contact / pair) | κ₊₊, κ×× | speeds +, × | growing root (×) |
|---|---|---|---|---|---|
| F, 0.2 | 0.207 (0.148 / 0.059) | −0.0159 (−0.0111 / −0.0048) | 0.0269, 0.0047 | 2.77, none | γ = 0.742 |
| F, 0.5 | 0.203 (0.146 / 0.057) | −0.0163 (−0.0108 / −0.0055) | 0.0255, 0.0042 | 2.82, none | γ = 0.787 |
| W, 0.2 | 0.397 (0.312 / 0.085) | 0.117 (0.115 / 0.002) | 0.0175, 0.0064 | 4.77, 4.27 | none |
| W, 0.5 | 0.393 (0.309 / 0.084) | 0.115 (0.114 / 0.001) | 0.0167, 0.0058 | 4.85, 4.44 | none |

- F's growing rates here (0.74–0.79 at L = 16, j = 1) are larger than Codex's 0.37–0.39 at L = 32, because the wavenumber is twice as large.
- Under W, the + and × speeds differ by 10–12% along the axis, against "+ real, × imaginary" under F.
- W's j = 1 real-axis poles at L = 16 lie just below the first coupled pair gap, with small residue (Z = 0.006–0.52). So at this box size they are pair-threshold features, not clean waves.

## What it means

- **The shear instability is a quadrature artefact.** Lumping same-orientation cells while averaging cross-orientation pairs gives the × shear a negative contact term. A consistent Galerkin Hodge operator flips that term to a positive one, of the same size as the + contact term's share. So a counted DK vacuum on a cubic complex can give both tensor polarisations normal stiffness and inertia.
- **The remaining failure is the time–space mismatch.** With W, the stiffness rises more than the inertia, and the long-wave tensor speed grows to about 4.5 c. In the space-only sea nothing ties the metric's time stiffness (from pair creation) to its space stiffness (mostly the contact term). GC104's Part B showed that counting time like space fixes the axis by symmetry. The next test is W in the Euclidean 4D sea, where the [111] and [123] isotropy and the one-G ratio are the open questions.

## Codex review corrections (2026-12-04, [review](../../review/EX-GC105_codex_review.md))

Scores stand; Codex reproduced the F small-q stiffnesses, F's growth rates, the W fits and the W pole residues from the archived records. Corrections to the reading:
- **"Tensor speed 4.3–4.8 c" is a fitted slope, not a measured wave.** The numbers √(K/κ(0)) describe the low-frequency kernel. The actual subthreshold poles at L = 16, j = 1 sit just below the coupled pair gap (0.6420–0.6427 against 0.6430 at m = 0.2; 1.1354–1.1369 against 1.1373 at m = 0.5), and most carry little tensor weight (residue Z = 0.0062 and 0.078 at m = 0.2; 0.028 and 0.52 at m = 0.5; Claude's archived scorer gives the same values). At m = 0.2 a speed of about 4.5 reaches the pair threshold already at q ≈ 0.08–0.09, so the lowest box mode (q ≈ 0.39) cannot show a clean wave branch. A direct speed needs W at |q| ≲ 0.04, with the internal momentum grid refined independently, tracking residue and distance from threshold. The summary line "W makes the tensor waves even faster" should be read as "W's fitted infrared slopes are larger".
- **No growing root follows directly.** For all four W cases Π_ren(j = 1) > 0 and every transition weight is ≥ 0, so the kernel is positive on the whole imaginary axis. This covers the tested axial modes in the locally subtracted model only, not the constraint system (lapse, shift) or off-axis modes.
- **The contact term carries the repair, but the cause is not isolated.** The contact change gives about 95% of the rise in K×× (−0.0111 → +0.1153 at m = 0.2; pair −0.0048 → +0.0018). Switching F → W changes both the metric vertices and the flat band, so the statement above that the instability "is a quadrature artefact" locates the change in the response; it does not show which of the two changes causes it.
- **Flat W dispersion in closed form.** With f(p) = (2 + cos p)/3, E_W² = Σ 4 sin²(p_i/2)/f(p_i) = |p|² + (1/12)Σp_i⁴ + O(p⁶). This matches the archived bands to 9e-17 and gives unit limiting speed in every direction; the quartic correction has the opposite sign from F's (Claude checked the expansion).

Codex's follow-ups: (1) W directly at small q along [100] and [111] at m = 0.2, as above; (2) in the 4D Galerkin sea, gate on positive temporal and spatial tensor matrices on the axis before scoring speeds, then compare polarisations and the photon along [111]; include lapse and shift before reading the spectrum as gravity.

## Possible next steps (not planned)

- GC104 Part B (Euclidean 4D) with W. W's non-identity flat M needs a Bloch perturbation with Sylvester-type square-root derivatives, or the exact block route with a 4D supercell. Score healthy signs, isotropy at [111], and 2K₊/K_N.
- Then the gauge identity with lapse and shift, with Y1 as the positive control (Codex).

## Files

- `src/exgc105.py` (run → `records/`, `flat_bands.json`, `run.log`).
- `src/exgc105_checks.py` → `checks.json`.
- `src/exgc105_score.py` → `EX-GC105_results.json`.
- `src/exgc105_recompute.py` → `EX-GC105_recompute.json`.

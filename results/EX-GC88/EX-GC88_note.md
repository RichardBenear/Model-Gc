# EX-GC88 — does the fermion's stiffness depend on where the Wilson weight sits? (results)

2026-12-03 | EXPLORATORY | PI CLOSED 2026-12-03 (Richard: "close 87-89", 13:17 UTC) | Claude | Plan `spec/EX-GC88_plan.md` (PI go-ahead 2026-12-03 02:23 UTC; frozen before the run). Codex 87 review priority. Cloud container (Linux, Python 3.13). 0.23 core-h (825 CPU-s) plus a short rerun of the binning reading, against a 2 core-h cap. Our construction; not LaViolette's Model G and not Chain Theory.

## Conclusion first

- **The sign survives the change; the size does not.** Moving the Wilson on-site weight from the site (A, 87's 3rN_x²) to the links (B, (r/2)Σ N_xN_y over the six neighbours) keeps the uniform physics identical but makes the fermion's stiffness **5.2–6.2 times larger**: K_f = 2.157 (m = 0.2), 2.134 (m = 0.5), 2.184 (m = 0) under B, against 0.385, 0.345, 0.418 under A. K_tot = 3K_s + K_f is **positive** for every mass under both prescriptions, and no axial mode is negative under either.
- **By the frozen interpretation: the attraction is robust to this choice; its strength is regulator-dependent.**
- ~~**The stiffness comes from the cutoff-scale doubler modes, not from the physical fermion** (reading). At the lowest mode (L = 32), the states near p = 0 (the physical fermion) contribute −10% (m = 0.2) and −18% (m = 0.5) of the total under A, and +7% under B. The doubler corners supply the rest. So the physical fermion's own share is small and its sign follows the placement; the large positive stiffness is a property of the lattice regulator's heavy modes.~~ **[Correction, Codex 88 review]** The momentum bins are broad regions of unequal volume (the central cube reaches |p_i| = π/2), and pair terms are split equally between bins by convention, so the split does not isolate the continuum particle or the doubler excitations. What it shows: at the lowest mode the central cube supplies about −10% (A) and +7% (B) at m = 0.2, and the rest comes from outside it. The stronger evidence that the stiffness is set at the cutoff scale is the controlled A/B change in the unbinned total.
- **Meaning for the mechanism.** 85–88 show that counted matter's vacuum, under local normal ordering, makes the firing rate resist gradients with the attractive sign, for a scalar and for a Wilson fermion under two placements. But the strength (G) is set by cutoff-scale modes and by how the regulator's terms are weighted. As in Sakharov's induced gravity, G is a property of the substrate's short-distance structure; here that structure includes a choice we have not derived.

## Scores (registered, not re-scored)

| | Quantity | Prediction | Result | |
|---|---|---|---|---|
| G1 | uniform-N spectrum, B vs formula | 1e-12 | ≤ 1.2e-14 | pass |
| G2 | A reproduces 87's K_f, L = 32 | 1e-8 relative | 2.6e-9 (m = 0.2), 4.6e-9 (m = 0.5) | pass |
| G3 | route 1 (finite differences) vs route 2 (exact perturbation), j = 1–4, L = 16 | 1e-7 absolute | ≤ 1.8e-9 for m = 0.2, 0.5 (both prescriptions); **1.4e-3 for m = 0** | **fail at m = 0** |
| G4 | LNO remnant a/\|ε_f″\|, B, L = 32 | ≤ 1e-4 | 1.2e-6 (m = 0.2), 6.4e-7 (m = 0.5), 9.3e-7 (m = 0) | pass |
| G5 | K_f^B; 3K_s + K_f^B | reported | positive at every mass (below) | |

**G3 at m = 0.** The massless Dirac field has exact zero modes at p = 0. Route 2 classifies states by the sign of their eigenvalue, and sign(0) = 0 drops those states from the occupied/empty pairing, so route 2 is wrong there. ~~Route 1 is confirmed at m = 0 by the full 3D real-space comparison (C2, 5e-11). This is a fault of the check route; the m = 0 numbers come from route 1.~~ **[Correction, Codex 88 review]** The m = 0 numbers come from route 1, but G3 at m = 0 remains a failed check. C2 supports route 1 only weakly here: both of its methods use finite amplitudes, and it samples one mode at L = 8. Treat the massless results, especially the positive massless B value, as primary-route evidence pending an explicit treatment of the zero-eigenvalue band. 87's exact massless bound (for A) does not carry over to B.

| m | K_f, A (L = 32) | K_f, B (L = 32) | B / A | K_tot interval, A | K_tot interval, B | smallest axial Π_ren (A, B) |
|---|---|---|---|---|---|---|
| 0 | 0.41810 | 2.18435 | 5.22 | [0.466, 0.540] | [2.231, 2.306] | 0.0160, 0.0839 |
| 0.2 | 0.38533 | 2.15664 | 5.60 | [0.434, 0.507] | [2.205, 2.278] | 0.0148, 0.0829 |
| 0.5 | 0.34482 | 2.13354 | 6.19 | [0.394, 0.466] | [2.182, 2.255] | 0.0132, 0.0820 |

The intervals are wider than 87's because the code widened every mass by the largest comparator error, which is the m = 0 G3 failure (1.4e-3, divided by k̂² ≈ 0.0385). With the massive cases' own comparator error (≤ 1.8e-9), the A intervals collapse back to 87's. Either way every interval is far above zero. Same-mass intervals are given in the Codex review section below.

## Doubler share (reading; lowest mode, L = 32)

Π_f,ren split by the internal momentum of the band states, binned by how many components have |p_i| > π/2 (0 = physical corner, 1–3 = doubler corners). Pair terms are split half to each state; the uniform subtraction is binned the same way. Check: for a uniform change of N every bin is zero to 1.3e-9.

| | corner 0 (physical) | 1 | 2 | 3 | total |
|---|---|---|---|---|---|
| A, m = 0.2 | −0.00154 | +0.00060 | +0.00979 | +0.00595 | 0.01480 |
| B, m = 0.2 | +0.00606 | +0.02782 | +0.03534 | +0.01364 | 0.08286 |
| A, m = 0.5 | −0.00239 | +0.00008 | +0.00962 | +0.00593 | 0.01325 |
| B, m = 0.5 | +0.00567 | +0.02748 | +0.03521 | +0.01362 | 0.08198 |

The split of the pair terms between their two states is a convention; the corner totals are a diagnostic, not a measurement of a physical share.

## Checks

- C1 flat spectrum, both prescriptions: ≤ 1.5e-14.
- C2 B in full 3D real space vs the block route, j = 1, L = 8: 5.0e-11 (m = 0), 4.1e-11 (m = 0.5).
- C3 every axial mode at L = 16, 24, 32 is positive under both prescriptions and all masses (smallest values in the table).
- F4-type stability: K_f changes from L = 24 to 32 by ≤ 0.1% (A) and ≤ 0.08% (B).

## Deviation

The doubler-share reading in the first run misclassified states at exactly p_i = π/2: round-off put cos(π/2) and cos(3π/2) on opposite sides of zero, so the binned response and the binned subtraction used different corners, and the bins did not vanish for a uniform N. I fixed the classification (|p_i| > π/2 strictly, with a 1e-9 tolerance) and reran only the binning (`python src/exgc88.py bins`). The first-run bins are kept in the results file under `bins_first_run_misclassified`. No score depends on the bins.

## Limits

Two placements out of many; r = 1; free fields; one loop; static N; LNO assumed. The physical-corner share depends on how pair terms are split. G is in lattice units and is regulator-dependent, as this run shows.

## Files

`src/exgc88.py` (main run; `bins` rerun); `results/EX-GC88/EX-GC88_results.json`, `run.log`.

## Codex review (review/EX-GC88_codex_review.md)

Verdict: the registered classification for the two massive fermions is accepted. Codex recomputed every nonzero axial mode at L = 32 by an independent projector route; the largest difference from our values is 3.75e-8 (A) and 9.0e-9 (B). Corrections applied above (struck text kept): the doubler-share bullet and the m = 0 G3 paragraph. Additions:

**Implied G.** G = 1/(4πK_tot), K_tot = 3K_s + K_f at L = 32, lattice units (`src/exgc88_review.py`, stored under `review` in the results file). This is a static response coefficient. 88 evolved no probe and measured no force.

| m | G, site A | G, link B | A/B |
|---|---|---|---|
| 0.2 | 0.16895 | 0.03549 | 4.76 |
| 0.5 | 0.18485 | 0.03586 | 5.16 |
| 0 (route 1 only, see G3) | 0.15796 | 0.03506 | 4.51 |

The G ratio is smaller than the K_f ratio because the scalar part 3K_s is the same under both placements.

**Same-mass intervals.** K_tot widened only by each case's own G3 error: m = 0.2: A [0.47026, 0.47105], B [2.24048, 2.24251]; m = 0.5: A [0.42996, 0.43050], B [2.21808, 2.21931]; m = 0 (own error 1.4e-3 / 1.2e-3): A [0.466, 0.540], B [2.236, 2.301]. The pooled intervals in the table above stay as registered.

**Why the placement matters.** The two Hamiltonians differ by an exact diagonal term, H_B − H_A = (r/2) β N_x (ΔN)_x. It vanishes when N is constant and is second order in the wavevector, the same order as the stiffness. So it changes K while leaving the uniform spectrum and the LNO subtraction unchanged. Codex's long-wavelength expansion gives the shift as 2⟨u₄⟩ − 2m⟨(1 − u₄²)/ω⟩ with u₄ = (m + W)/ω. That comes to +1.80447 − 0.03271 at m = 0.2 and +1.84525 − 0.05628 at m = 0.5, which matches the fitted B − A differences (1.77131, 1.78872) to within 5e-4. The change is dominated by the occupied-sea expectation of the added term. Nothing here picks one placement over the other.

**Codex's next steps.** (1) Find a physical criterion for the placement before more scans. With positive N, B's Wilson operator is a weighted graph Laplacian that annihilates a constant spinor, while A's annihilates a spinor proportional to 1/N. Decide which profile is a locally constant physical spinor in our counting normalisation, derive it independently of K, and test both rules on a smooth nonuniform N. If counting leaves it open, keep both as candidate models with a conditional G for each. (2) In a source–probe force test, keep both predictions; do not choose the placement by the force. (3) Repair the massless G3 comparator (degenerate zero band) and rerun it at the registered modes.


# EX-GC174Y — Shared-strain multiplet: internal ring, conformal (Newtonian) channel, Wilson-strength robustness (plan, frozen)

2026-12-23 · EXPLORATORY · Claude · CVM, our construction. Frozen before production.
Go-ahead: "looks good so go ahead and 8 core-hrs is ok." (Richard, 21:38 UTC), answering Claude's proposal (ring at
two spacings, conformal ripple "one G, both channels", Wilson r 0.5 and 1.5 or 2), after ChatGPT's review of GC174X.
Cap 8 PC core-h, 8 workers; in-run stop 7.5. Builds on EX-GC174X (same engine `src/exgc174x.py`, same boxes).

## Prior-work check
```
Prior-work check
- Question: does GC174X's attractive cutoff-scale response survive (a) the full internal ring, (b) the conformal
  (Newtonian) channel with one G, (c) a change of Wilson strength?
- Searches run: build_catalog --search "conformal", "lapse channel", "supertrace", "boson fermion cancellation",
  "graviton mass uniform"; grep conf1 in src/ and results/.
- Closest earlier studies:
  GC172: twisted fermion ring + untwisted boson ring as regulator -> wrong-sign G (finite mass-imbalance term).
  GC138: "one G" on a random 2+1D spinor substrate failed; conformal channel spoiled by a non-invariant point re-spacing.
  GC140/GC147 stage 0: conformal channel continuum-like on later constructions (one G fit acceptable in GC140).
  GC89: flat-equivalent Wilson placements gave opposite gravity signs.
  GC174X: Einstein sign 12/12 (tensor), 1/a^2, but lattice fermion alone has the opposite sign; scalars 1.55x larger.
- What is new: the ring and the conformal channel on construction B with the shared-strain multiplet; r dependence.
- Could existing data answer it? no (no ring curvature, no conformal B runs, only r = 1).
- Would the result change our direction? yes: a ring sign flip or an r-dependent sign would stop this route; one G in
  both channels would make it the strongest induced-gravity result in the programme.
- Class: extension/discovery.  Recommendation: run.
```

## Setup (decided before any production number)
Boxes C32 (a = 1/4) and F64 (a = 1/8), ripple physical 8, transverse physical 2, EX-GC158 Bloch blocks, masses ±0.3 and
±1.2 physical, eps 0.01, translate trick Π = 2[ln det(+eps) − ln det(flat)]/eps² (checked on the dev box: ±eps
builds identical for conf1 too). Driver `src/exgc174y_run.py`. Signed action S = ln|det D| − 2 ln det P; scored
quantities use the paired even part (±m), and the unpaired signs are reported.
- **ring**: n = 4, t = 0.5 (lattice units; a lattice-scale structure, as GC171/174C). Fermion modes k = π/4, 3π/4
  (weight 2 each; k and 2π − k give the same |det|, checked exactly on the dev box), bosons k = 0 (from EX-GC174X
  records), π/2 (weight 2), π. Flat, cos1, cos2.
- **conf**: conf1 ripple n = 1, 2 (volume-preserving conformal factor, regular points remapped to density √g); flat from
  the EX-GC158 (fermion) and EX-GC174X (boson) records.
- **wils**: Wilson strength r = 0.5 and 1.5 (fermion and boson share r); flat, cos1, cos2; no ring.

Einstein–Hilbert reference (`src/exgc174y_eh.py`, `results/EX-GC174Y/eh.json`): for these metrics a single covariant
∫√g R term gives D_conf / D_TT = **−12.000** (independent of L; checked against 6∫(∂σ)²). The continuum box-cutoff target is
not usable for the conformal channel (its transverse momentum cutoff is not covariant; dev values 10× / 900× off for
fermion / scalar), so the conformal channel is scored against the EH ratio only.

## Gates
- H1 ring symmetry: |ln|det D(k)| − ln|det D(2π − k)|| ≤ 1e-9 relative on one C32 block (dev box: 0 exactly).
- H2 coordinate invariance: flat space re-spaced (gaugez, eps 0.05) changes ln det by ≤ 1e-6 relative (dev: 7e-11).
- H3 identity D†D = P_B⊗I in flat space at r = 0.5 and 1.5 ≤ 1e-12 (dev r 0.5: 8.9e-16).
- H4 the k = 0 ring boson equals the EX-GC174X B0 record (same block, same mass) to 1e-10 relative.

## Forecasts (scored as written)
- R1 ring sign: paired even signed D with the ring is negative (Einstein) at both masses, C32 and F64 (4 values).
- R2 ring size: |D_ring| / |D_no-ring| between 1 and 4 at F64 (both masses). (4 ring modes; heavier modes suppressed.)
- R3 ring cutoff scaling: |D_ring(F64)| / |D_ring(C32)| between 2.5 and 6.
- N1 one G: the no-ring signed ratio D_conf / D_TT is −12 within 25% (−9 to −15) at F64, both masses.
- N2 conformal sign: D_conf > 0 (the EH sign of the conformal channel) at C32 and F64, both masses.
- W1 Wilson robustness: signed paired even tensor D negative at r = 0.5 and 1.5, F64 and C32, both masses (8 values).
- W2 imbalance stability: |B_even / F_even| (scalars vs fermion alone) between 1.2 and 2.0 at r = 0.5 and 1.5 (F64).
If W1 fails, the GC174X sign is set by the lattice form, not by the shared-strain rule.

## Recomputation and cost
`src/exgc174y_recompute.py` rebuilds all box totals from block values and weights and rescored R1, N1, W1 by a separate
path; shared dependency: the records and the EX-GC158/174X records. Cost test (cloud): C32 ring task 186 s. Estimate PC:
C32 0.3, F64 ring 2.5, conf 0.7, wils 2.1 → ~5.6 core-h; stop 7.5. Order C32 then F64.

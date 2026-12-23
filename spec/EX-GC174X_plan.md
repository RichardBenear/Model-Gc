# EX-GC174X — Shared-strain bosons for the construction-B spinor, with no Pauli–Villars (plan)

2026-12-23 · EXPLORATORY · Claude · CVM, our construction. **Plan only.** Production waits for Richard's go-ahead and
a cap, after ChatGPT/Codex finishes EX-GC174W. A cloud development check (~0.13 core-h, recorded below and in the LOG)
was run to build the operator and measure cost.

## The question in one line
If every Dirac field on the exact-geodesic Delaunay points (construction B, GC147–158) comes with four real bosons
whose operator is the *spin-free* square of the same Wilson-Dirac operator (same edges, weights, cell volumes and
Bloch signs, but no spin transport), does the vacuum cancel the uniform-strain (graviton-mass) term by itself, and
what sign of 1/G is left from ripples?

## Prior-work check
```
Prior-work check
- Question: does "4 real spin-free scalars per Dirac field on the same B geometry" cancel the uniform-strain term
  without PV, and what ripple (k^2) response and odd-in-mass part remain?
- Searches run: build_catalog --search "spin-free scalar", "Lichnerowicz", "boson fermion cancellation",
  "supertrace", "graviton mass uniform"; grep of spec/ for 174.
- Closest earlier studies:
  GC152-153: Wilson-Dirac on B has an odd-in-mass ripple term; +-m PV pairing removes it.
  GC155-158: B lattice matches continuum for m a <= 0.15; thin box continuum has the anti-Einstein sign.
  GC172: boson ring as regulator cancels vacuum terms but gives wrong-sign G (K = 0.0179 STr m^2 ln m^2).
  GC174C/V (Codex): shared strain P_B reproduces the Wilson-ring square; D^dag D = P_B x I - [C,C] gg + [W,C] g.
  GC174W (Codex, desk, open): spinor lives on vertices but the 174B volume modes live on simplices (support mismatch).
  GC28D/GC113: Sakharov action; STr M^4 = 0 vacua.
- What is new: bosons built from the spinor's own geometry on construction B, signed (no PV) vacuum; uniform strain,
  odd part and ripple measured on the exact solver.
- Could existing data answer it? partly (174V algebra predicts the flat/uniform cancellation; ripple sign unknown).
- Would the result change our direction? yes: an attractive, PV-free ripple response would give the vacuum-
  microstructure branch its gravity mechanism; a wrong sign or a large odd part closes this boson placement.
- Class: extension/discovery.
- Recommendation: run after GC174W, small (see cost).
```
**Caveat raised by GC174W.** Here the bosons sit on the *vertices* with the spinor (one scalar per vertex per
component). GC174B's frame-invariant volume modes sit on the 4-simplices. This study tests the vertex placement only.
If GC174W decides the bosons must live on simplices, this test answers a narrower question and should say so.

## Construction (engine `src/exgc174x.py`)
- Fermion: `exgc137b.Curved.operator(m)` on `exgc147.Geo` (Wilson r = 1, Spin(4) transport U, Bloch signs).
  Optional internal ring per GC171/174C: per ring mode k, Wilson mass M_k = t(1-cos k) and twisted mass
  i t sin k γ5 V (antiperiodic k for fermions, periodic for bosons, t = 0.5).
- Boson: D0 = the same operator with every U set to the identity; P_B = ¼ tr_spin(D0† D0) (+ μ_k² V² on the ring).
  P_B only uses edge weights, the dot products of edge directions at each site, and cell volumes. No spin data.
- Signed vacuum per block: Γ = 2 ln det P_B − ln|det D| (4 real scalars = 2 complex against one Dirac).

## Development check (done, cloud, ~0.13 core-h)
Box L = 8 (transverse 4), Bloch blocks Lt = 8 (half set, weight 2), no ring, masses ±0.3 and ±0.6, metric step 0.01.
- **Identity gate.** Flat and uniform strain: D†D − P_B⊗I = 1.8e-15 (both spin-free and true operators). Ripple
  (cos1, ε 0.05): 0.011, as expected, because the spin connection is not zero there.
- **Uniform strain is cancelled exactly.** Signed second derivative |Π_uni| ≤ 1.5e-7 against 2360–3440 for the
  fermion alone (10⁻¹⁰ relative), with no PV and no ring. This is the graviton-mass term that needed PV before.
- **Ripple (D = 2(Π₂ − Π₁), same convention as GC155):** fermion only: even part +214 / +197, odd part +28 / +59
  (m 0.3 / 0.6). Signed: even part −56 / −66, odd part +20 / +40.
  - The bosons overshoot the fermion's even part: the sign flips relative to the fermion alone.
  - The odd-in-mass part is **not** cancelled. It falls only by ~30% (m 0.3) and ~32% (m 0.6). So ±m pairing (or an
    equivalent) is still needed in curved backgrounds. This corrects my PR #233 hope that the odd part might vanish.
  - The box is thin (GC173: thin boxes can show the anti-Einstein sign in the continuum too), so the sign above is not
    yet the physical answer. Step 0 below supplies the target.

## Stages (production, after go-ahead)
0. **Continuum target (desk, before any lattice run).** Extend `exgc173_cont.py` with the minimal scalar (ξ = 0)
   propagator and compute, for the same boxes, ripple numbers, mass pairs and the infinite-transverse integral,
   the signed continuum D for "4 scalars − 1 Dirac", and also the ξ = 1/4 variant (spin-traced square). Freeze them.
1. **Uniform strain with the ring** (n = 4, t = 0.5): forecast signed Π_uni = the twist-only number from the ring
   spectrum (computed in advance from the flat blocks). Gate: agreement to 1e-6 relative.
2. **Odd part with ±m pairing** of the whole multiplet (fermion and its 4 bosons at +m and −m): forecast odd part
   cancels to round-off (it does by construction). The scored quantity is the even part.
3. **Ripple sign and size**: L = 8, 16, 32 at a = 1/8 (ripple wavelength in cells as GC158), masses 0.3–1.2 paired.
   Score against Step 0: sign matches the ξ = 0 continuum (attractive, a1 adds) and size within 15% at m a ≤ 0.15
   (GC155 window), versus ξ = 1/4 (a1 cancels, GC172-like).
4. **Wide box** only if 3 passes: the GC173 infinite-transverse quadrature at 2–3 small-p points (lattice excess was
   7–32% there for the fermion).

## Cost
Measured: one L = 8 build (combi ~23 s once, geometry 2–16 s) plus one mass, both signs, 7 metrics × 128 blocks
≈ 150 s cloud. Stage 3 at L = 8/16/32, 4 paired masses, scales roughly with L (supercell volume) → ~2–4 core-h cloud;
the ring (n = 4 modes) multiplies Stage 1 by 4 but uses only flat/uniform blocks. Total estimate 4–10 PC core-h
(Richard's PC is ~2.4× slower per core on large boxes). Measure on the PC first. Suggested cap: 10 PC core-h,
own stop at 6 after Stage 3 L = 16.

## Not claimed
No particle, no matter source, no Lorentzian dynamics. The bosons are a hypothesis for the counting, not derived from
GC174W's microscopic interaction. Only Richard closes this study and approves compute.

## Pre-run implementation spec (frozen before production, 2026-12-23, after Richard's go-ahead)
Go-ahead: "GC174W completed. Go ahead with your plan and 10 PC core-hours. Use up to 8 cores." (Richard, 18:44 UTC).
GC174W (Codex) found that simplex-centred volume modes cannot pair the vertex spinor (count mismatch) and left an
event-centred design open. GC174X is that event-centred case: 4 real scalars per vertex, the spinor's own support.

**What changes from the stages above (decided before any production number):**
- Stage 3 reuses the **EX-GC158 fermion records** (committed, block by block, PC). The new runs compute only the
  bosons on exactly the same builds, blocks and masses: `src/exgc174x_run.py`, boxes C32 (a = 1/4, physical ripple 8),
  F64, F128, F256 (a = 1/8, physical ripple 8, 16, 32), transverse physical 2, masses ±(0.3, 0.6, 0.9, 1.2) physical,
  eps 0.01, EX-GC158 translate trick. No internal ring in Stage 3 (pure multiplet: one Dirac + 4 scalars).
- Boson kinds: B0 = ¼ tr_spin(D0†D0), U → 1 (the hypothesis). BS = ¼ tr_spin(D†D) with the true U (the
  "spin-traced square", the alternative), on C32 and F64 only (diagnostic).
- Stage 2 is automatic (the ±m pairing of the whole multiplet). The scored lattice quantity is the **paired even part**
  D̄ = ½[D(+m) + D(−m)] of the signed action S = ln|det D| − 2 ln det P, per mass. Einstein sign = negative D (same
  sign as D_EH, EX-GC158 convention).
- Stage 4 (wide box) is not run in this cap.

**Leading-order expectation (heat kernel, Λ² part).** Fermion alone: ½ tr a1 = −R/6; each scalar a1 = (1/6 − ξ)R.
The cutoff-scale R coefficient of S is ∝ R/6 + 2(1/6 − ξ)R: ξ = 0 (B0) gives R/2 = 3× the fermion alone and the same
(attractive) sign; ξ = 1/4 (BS-like) gives 0 (cancels, the GC172 route).

**Gates (fail = stop and report):**
- G1 flat identity ‖D†D − P_B⊗I‖ ≤ 1e-12 on one C32 block; G2 frame-gauge: P_B on the 'gauge' metric (pure frame
  rotation) equals flat to 1e-10 relative (small box); G3 the cloud fermion ln det of one C32 block reproduces the
  GC158 PC record to 1e-8 relative; G4 uniform strain with ring n = 4 (t = 0.5, bosons periodic, fermions
  antiperiodic in the ring) on the L = 8 dev box: signed Π_uni equals the twist-only number computed from the bosons
  alone, to 1e-6 relative.

**Scores (forecasts):**
- S1 sign: D̄_signed(B0) < 0 (Einstein sign) for all 4 masses on F64, F128 and F256 (12 values).
- S2 size relative to the fermion alone: ratio D̄_signed(B0) / D̄_fermion between 1.5 and 6 (leading order 3) at F64
  and F128, all masses.
- S3 cutoff scaling: |D̄_signed(B0)| at F64 over C32 (same physical box, spacing halved) between 2.5 and 6 for all
  masses (leading order 4, Λ² ∝ 1/a²).
- S4 continuum check of the boson: the PV-weighted combination (EX-GC158 weights 1, −2, 9/7, −2/7 over the 4 masses,
  paired) of −2 ln det P_B on F256 lies within 15% of the continuum minimal scalar (ξ = 0) in the same box
  (`src/exgc174x_cont.py`, Lam 6, zf 4, as the EX-GC158 targets), and closer to it than to the continuum spin-traced
  square.
- S5 (alternative): |D̄_signed(BS)| < 0.3 |D̄_signed(B0)| at F64 for all masses (a1 cancels with the spin-traced square).

Separate recomputation: `src/exgc174x_recompute.py` reads only the raw block records (both studies) and rebuilds D,
the pairings and S1-S5 without the scorer; the continuum boson is recomputed by a second formula (explicit
Σ_a E_a† S² E_a + m² S² matrix instead of the spin trace). Shared dependencies: exgc137b/147/155 geometry and the
EX-GC158 records.

Cost: measured C32 boson task (B0 + BS) 105 cloud s ≈ the GC158 fermion PC task (103 s). Estimate PC: C32 0.1,
F64 1.4, F128 1.6, F256 3.8, combis ~0.5 → ~7.5 core-h. In-run stop 9.5 core-h (order C32, F64, F128, F256, so a stop
truncates the largest box). Workers 8 (3 at L = 256 for memory, as GC158).

## Addendum 1 (before any lattice production record was seen, 2026-12-23 ~19:40 UTC)
Gates G1-G4 pass (`results/EX-GC174X/gates.json`: 1.8e-15, 9.6e-16, 1.8e-16, 1.8e-7). Continuum targets done
(`results/EX-GC174X/cont.json`). Two things in the continuum bear on frozen scores; the scores stay as frozen and are
scored as written, with these facts reported beside them:
1. **The spin-traced square equals the minimal scalar for these ripples** (BS = B0 to 1e-8 at all L and masses;
   the second formula B0b agrees to 1e-8). Reason: for a TT ripple the first-order scalar curvature is zero, so only
   the integrated second-order local terms enter, and in the spin trace R/4 and the ω² term cancel there. My
   "ξ = 1/4 cancels a1" premise for S5 does not hold for TT ripples, so S5 is expected to fail, and S4's "closer
   than BS" clause cannot discriminate.
2. Continuum ratio signed/fermion-alone (cutoff Lam 6) is 1.28-1.33 (L 8), 1.18-1.21 (16), 1.10-1.12 (32), below the
   S2 window (1.5-6), because the fermion's box-cutoff number is not Λ²-dominated in this thin box. The continuum signed
   value is negative (Einstein sign) at every L and mass, as S1 forecasts. PV-weighted continuum (diagnostic only): fermion
   +0.00262 (anti-Einstein, the GC158 thin-box result), scalars −0.00543, sum −0.00281 (Einstein sign) at L 8.

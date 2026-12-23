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

# Claude review of `CVM_research_status.md` (Draft 0.1)

2026-12-21 · Claude · Review only: no runs, no rescoring, no closures. CVM, our construction.

Reviewed: [`CVM_research_status.md`](../CVM_research_status.md) at commit `408d8d9` (main), checked against the study
notes, plans, source files and records in this repository and against `paper/main.tex` of
[cvm-induced-gravity](https://github.com/RichardBenear/cvm-induced-gravity) v3.4 (commit `0a1e6ce`). Every point below
cites the record it rests on. Where I am inferring rather than reading a record, I say so.

## 1. Summary

1. **Most of the history is accurate.** Every number I spot-checked matches its note (GC92 0.75%, GC95 4.4%, GC134
   0.996 with C6 failed, GC135 1.0007 / 1.026 / 0.18, GC140 30–60%, GC141 5.2e-5, GC142 −24.6%, GC145 H4 failed,
   GC147 stopped after Stage 1, GC154 +0.352 / −1.198 / 5.8×, GC158 −0.147 vs −0.157). I found no invented result.
2. **The draft treats two different "regular lattices" as one, and this matters most for the decision paragraph.**
   GC116–135 and GC159-P15–P24 use the labelled cubic Dirac–Kähler / Whitney lattice with the spinor vertex, signed
   Pauli–Villars (PV) design A and local normal ordering (LNO). GC155–158 use the *random-substrate spinor operator*
   (exact geodesics, Voronoi weights, intrinsic frames, `src/exgc147.py`) placed on a regular point set. The good
   convergence results of GC155–158 belong to the second construction. The dynamical results of GC132/135 belong to the
   first. See §3.
3. **Several GC159 sub-studies did not use the most advanced version of the construction they work in.**
   P2d–P5 use the unpaired positive-mass PV set (0.3, 0.6, 0.9, 1.2) that GC152–153 showed is dominated by a lattice
   term odd in the mass. P15–P24 work at mass scale s = 1, the coarsest setting, where GC124 and GC132 measured the
   largest lattice artefacts. P20 obtains its gap only with an unsigned determinant. No GC159 document cites
   GC152–157.
4. **P23 and P24 largely repeat GC132 and GC135** (constraint behaviour of the clock and shift, relabelling residual at
   finite momentum) on the same labelled-lattice family. P22 partly repeats GC142. P2d revisits GC137A's question with
   the older regulator set. See §5.
5. **The draft leaves out the tensor-sector programme (GC103–126), the counting-rule studies (GC97–101, GC128) and the
   equivalence-principle results for knots (GC96, GC123).** Several of these bear directly on the proposed
   priorities, especially priority 1 (mass and inertia). See §4.
6. **On priorities:** I agree that mass generation and sourcing are the open core questions. But priorities 2 and 3
   are one question (the constraint sector), and priority 1 has more groundwork than the draft credits. My suggested
   order and the cheapest next steps are in §7.

## 2. Corrections by section

| # | Draft location | Draft says | Records say | Suggested change |
|---|---|---|---|---|
| C1 | Decision paragraph | "Use the regular lattice for controlled comparisons and access to its existing dynamical calculations." | The dynamical calculations (GC132, GC135) use the labelled DK/Whitney lattice (design A, `exgc117.respB`). The controlled continuum comparisons of GC155–158 use the random-substrate spinor operator on a rank-1 regular point set ([`src/exgc155.py`](../src/exgc155.py) line 1: "the CVM 4D spinor construction (exgc139/exgc147…) on a REGULAR point set"). | Name the two constructions separately (see §3). |
| C2 | Scale and convergence, GC155–158 row | "Regular-grid refinement isolated spacing effects. GC156 missed… GC157 missed its rate test." | Lists only the misses. [GC155](../results/EX-GC155/EX-GC155_note.md) A1 passed: the regular point set gives the same response as Poisson points (+2.19 vs +2.06), so randomness was not the cause of the wrong sign. [GC157](../results/EX-GC157/EX-GC157_note.md) Q1 and Q3 passed: at spacing 1/8 and 1/16 the construction matches the continuum to 0.4–0.5% of the Einstein value. The cause of the GC147–153 wrong sign was fields too heavy for the spacing (Compton length 1–3 spacings); the construction is continuum-accurate once m·a ≤ ~0.15. | Add both positive findings. They are the main result of GC155–157. |
| C3 | GC158 | "fine-grid coefficient −0.147 versus continuum −0.157 in Einstein units… still far from the large-volume Einstein limit." | Correct numbers, but a negative value in Einstein units means the **opposite sign** to Einstein's equation on this thin 2×2×2 torus ([GC158](../results/EX-GC158/EX-GC158_note.md)). The continuum reaches the Einstein sign only in boxes several Compton lengths wide ([GC154](../results/EX-GC154/EX-GC154_note.md): 0.77 of Einstein at s = 4). | State the sign explicitly: "lattice and continuum agree; both have the anti-Einstein sign in this thin box." |
| C4 | GC135 | "the constraint-sector growth rate about 0.18 times the light-speed frequency. Tensor agreement and the growth problem coexist." | True at s = 1. [GC132](../results/EX-GC132/EX-GC132_note.md) showed the rate halves when s halves (0.18 → 0.09, ∝ √ρ_g ∝ s) and the relabelling residual ρ_g falls as s^2.1. GC135 notes that s = 1/2 at k = μ was outlined but not run. | Add the s-scaling. Without it the growth reads like a fixed property rather than a finite-spacing artefact that vanishes in the continuum limit at low k. |
| C5 | GC124–131 | "GC127's static solution was already understood as a saddle. Its first Stage 2 verdict remains failed." | Accurate but one-sided. [GC127](../results/EX-GC127/EX-GC127_note.md) Stage 1 passed every forecast (γ = 1.007, G_clock/G_tensor = 0.9956) and Stage 2c passed (pure-gauge cost ≤ 0.16% of TT to amplitude 0.5). | Add Stage 1 and 2c. |
| C6 | GC124–131 | "GC129 missed three initial checks." | [GC134](../results/EX-GC134/EX-GC134_note.md) showed all three were grid error (one G 0.921 → 0.996, growth −2.5% → −0.76%). The draft mentions GC134 later but does not connect them. | Say "GC129's three misses were grid error (GC134)". |
| C7 | GC119–122 | "GC122 Stage 2 explored fluctuating triangulations, with failed additivity and sampler checks among its limitations." | The main finding of [GC122 Stage 2](../results/EX-GC122/stage2/EX-GC122_stage2_note.md) was B3: the deficit angle from a counted point mass is the same at k0 = 0 and 4 (ratio 1.01 ± 0.27) although the induced G differs 5.7×. With fixed time slicing the deficit does not track G because the Hamiltonian constraint is not imposed. | Add B3. It is the earliest direct evidence on priority 2 (sourcing needs the constraint). |
| C8 | GC119–122 | "GC120 compared entanglement per area… Agreement depended on spectrum and spacing. Two M6 forecasts missed." | [GC120](../results/EX-GC120/EX-GC120_note.md) also found agreement of S/A with 1/(4G) to +3.7% (M4ln) and −1.6% (both) for the other two spectra. | Give the passes too. They are the basis for priority 4. |
| C9 | Random events, GC136–141 | "Several random constructions showed no extensive uniform shape term within precision." | Correct. Also the 2+1D and 4D Hodge results (GC133 D/E: random −0.00007 ± 0.00023 vs lattice +0.00397; 4D 13.6 SE apart) and 4D spinor (GC137A: 0.4% of the grid's term) are scored passes. | Optional: cite GC133 and GC137A explicitly, since P2d re-asks this question. |
| C10 | GC147–148 | "The tensor response in boxes 8 and 12 had the opposite sign…" | Box 12 is GC148, a separately registered study. Fine as a grouping. GC153 later showed that the GC147–152 positive-mass values were dominated by the odd-in-mass lattice term. | Add "(later shown artefact-dominated, GC153)" to the row so a reader does not reuse 147–152 numbers. |
| C11 | Source boundary | "paper v3.4" used as a source | Paper v3.4 predates GC147–158. Its "Next steps" item 2 ("Newton's constant in four dimensions… boxes of about twelve") was attempted in GC147–148, and GC153–158 explain why it needs light fields and wide boxes. Its random-substrate section statement that the 4D flat response "matches the continuum within statistical precision" refers to GC137A, not GC147+. | Note that the paper is not yet updated for GC147–158. A paper update belongs in the baseline's to-do list. |
| C12 | "What moved", item 2 | "Randomness alone was insufficient in the earlier approximate construction." | Supported by the GC141 control (0.31 per flavour with the GC137 B1 builder). | No change. |

## 3. Which construction is the most advanced?

There are three distinct constructions, not two. Each is the most advanced for a different job.

| | A. Labelled DK/Whitney lattice | B. Exact-geodesic spinor on a point set | C. Continuum reference |
|---|---|---|---|
| Code | `exgc117/118` (linear), `exgc129` (nonlinear), `exgc132/135` (dynamics) | `exgc139` → `exgc147` (fast builder) → `exgc153` (±m pairing) → `exgc155` (regular points, Bloch) | `exgc137c`, `exgc154_cont`, `exgc155_cont` |
| Best version | Spinor vertex V_R with the periodic form from GC126, nonlinear spin connection (GC129), PV design A, LNO by cell shape; s ≤ 1/2 or the M4ln spectrum (GC119) to shrink lattice terms | Exact geodesics (GC139/141), per-vertex spin lifts, PV set paired ±m (GC153), fields light enough that m·a ≤ ~0.15 (GC157) | Exact curved Dirac operator; cutoff not covariant (GC147 G3) but PV sums converge |
| What it has shown | One G 0.2490–0.2500, graviton speed 1.000, ghost-free (GC118–126), γ ≈ 1 (GC127/134), real-time waves (GC135), approximate constraints | Exact relabelling invariance in 4D (GC141); no extensive shape term (GC133/137); continuum accuracy at fine spacing (GC157/158) | Sign and size targets |
| Main limitation | Relabelling residual ρ_g ∝ s^2.1, growing constraint modes ∝ s (GC132); needs LNO | Euclidean only; no real-time machinery; Einstein regime needs ~130 cells across (GC158) | Not a discrete model |

Consequences for the draft:

1. **The decision paragraph is right that B is the reference for coordinate freedom**, but it should add the two
   upgrades made after GC141: ±m pairing (GC153) and m·a ≤ ~0.15 (GC157). Without them, B's responses are dominated by
   lattice terms (GC152/153), whatever the point set.
2. **"Random vs regular" is a choice of point set inside B, not a choice of construction.** GC155 A1 showed the point
   set does not change the response once the operator is fixed. What randomness buys (GC128/133/137) is the absence of
   the uniform shape terms that LNO subtracts in A. This distinction should replace "random construction vs regular
   lattice" throughout.
3. **GC159 sub-studies and the construction they used:**

| Work | Construction used | Gap from the most advanced version |
|---|---|---|
| P1–P2c, paired relaxation | B with GC151 relaxation | Fine for the update-error question it answers. |
| P2d, P3, P4, P5 | B (`exgc147`) with the unpaired PV set (0.3, 0.6, 0.9, 1.2; weights 1, −2, 9/7, −2/7) ([`src/exgc147_run.py`](../src/exgc147_run.py) line 16, used through `exgc159p2b_pilot`) | GC152–153 showed the positive-mass-only response is dominated by an odd-in-mass lattice term (at s = 1/4: D(+m) −0.126, D(−m) +0.127, even part +0.001). P2d's "persistent bulk term unresolved" may be this term. **Highest-priority fix in this review.** |
| P7–P14 | Separate layered / scalar toy models | Not CVM's vacuum operator; useful as screens only. P14 says so itself. |
| P15–P18, P21–P24 | A, design A at s = 1 ("full mass scale", P17), LNO | s = 1 is where GC124 (graviton mass 2.98 μ raw), GC132 (ρ_g 2.4%) and GC131 (frame term 0.61 of tensor stiffness at s = 1/√2) are largest. Results that depend on small residuals (P23, P24) should be checked at s = 1/2. |
| P19 | Single Wilson probe (P7 operator) | Not the vacuum's own fermion; the draft notes this. |
| P20 | Flat spin-free Whitney form operator, **unsigned** determinant, lattice as cutoff | The CVM vacuum is PV-signed. P20 itself reports that with the signed design A scaling the minimum stays at zero (P20 README, "The key restriction"). So in the actual CVM regulator scheme no gap has been found. The draft mentions this but should put it first. |

No study has combined the intrinsic (B) transport with the P20–P21 mass question. I checked every GC159 README and
the P-series sources: P7–P24 do not call `exgc139/147`.

## 4. Accomplishments missing from the draft

| Studies | Result | Why it matters for the baseline |
|---|---|---|
| [GC96](../results/EX-GC96/EX-GC96_note.md), [GC123](../results/EX-GC123/EX-GC123_note.md) | Knots: active, passive and inertial mass agree (gap ∝ h^2.14), Laue inertia to 0.1%, a frozen third-law ratio matched ≤ 0.017%; GC123 absolute pull forecast passed prospectively (−0.24%). | Priority 1 asks to "compare rest energy, kinetic response and clock response including binding". GC96 did exactly that for supplied knots. The genuinely open part is only the *origin* of the mass and the interaction. |
| [GC97](../results/EX-GC97/EX-GC97_note.md), [GC99](../results/EX-GC99/EX-GC99_note.md), [GC100](../results/EX-GC100/EX-GC100_note.md), [GC101](../results/EX-GC101/EX-GC101_note.md), [GC128](../results/EX-GC128/EX-GC128_note.md) | Counting rule: weight = lapse × proper volume × proper densities. Dirac solitary waves with contact interactions fall universally only when the contact spans a d-simplex (2D: s = 3; others off by −(3−s)E_int/E within 0.04%). Schwinger meson: flux weight N^2 ruled out. | P20 adds a four-fermion attraction per cell. GC99–101 say which placements of such a contact keep the equivalence principle. P20 should be checked against this rule before anything is built on it. |
| [GC112](../results/EX-GC112/EX-GC112_note.md)–[GC119](../results/EX-GC119/EX-GC119_note.md) | Tensor sector: one-G ratio 0.249; Hodge-coupled fermions give a spin-2 ghost (GC114, cause found in GC115); spinor-coupled fermions plus heavy PV partners are ghost-free (GC116–118); M4ln spectrum gives one G 0.2500, speed 1.000 (GC119). | This is why the spinor vertex, not the bare Hodge/Whitney operator, is the advanced fermion. P20's spin-free form operator is the pre-GC116 operator (harmless in flat space, but should not be carried to curved tests). |
| [GC121](../results/EX-GC121/EX-GC121_note.md) | Number = volume removes the mean Λ. | One of the three counting principles the draft lists. |
| [GC124](../results/EX-GC124/EX-GC124_note.md)–[GC126](../results/EX-GC126/EX-GC126_note.md) | Raw graviton mass shrinks with s without tuning; spinor TT weight positive; PI accepted the ghost-free reading (2026-12-08). | Settled questions that later work should not reopen. |
| GC132 s-scaling | Growth rate ∝ s, ρ_g ∝ s^2.1. | Changes how priority 3 should be attacked (§7). |
| GC155, GC157 | Point set does not matter; continuum accuracy at m·a ≤ 0.15. | See C2. |
| CVM paper | Zenodo releases v1.0–v3.4 (all-versions DOI 10.5281/zenodo.24909221). | The baseline should say which results are published and which are not yet (GC147–159). |

## 5. Duplication audit

| Later work | Earlier work it overlaps | Overlap | What is new |
|---|---|---|---|
| P23 (clock and shift as constraints) | GC132 D2 (lapse time stiffness ≤ 0.13% of tensor, → 0.004% at s = 1/2; "N is a constraint"), GC135 (real frequency), GC127 (static solution is a saddle; clock acts as a multiplier) | High. Same construction family, same question. | Nonlinear-engine background and explicit shift coupling. P23 does not cite GC132's s-scaling. |
| P24 (displacement test) | GC132 ρ_g (relabelling residual 2.4% at s = 1, 0.54% at s = 1/2; mixed time-space couplings 7–8% weak); GC141 (exact on B) | High. P24's "fails exactly, small at long wavelength" is the GC132 finding. | Operator-level (pre-integration) statement. A one-number comparison of P24's residual with ρ_g, and a rerun at s = 1/2, would show whether it is the same artefact. |
| P22 (photon) | GC142 (photon −24.6% of K_DK on lapse stiffness) | Partial. Draft already says the observables differ. | Combined determinant in the tensor and clock channels. |
| P2d–P5 (uniform and local shear on random points) | GC133 D/E, GC137A (no extensive shape term on random substrates); GC151 G1; GC152–153 (odd-in-mass term) | Medium. | Many seeds and probe-noise separation; but with the unpaired regulator set (§3). |
| P15–P16 | GC127, GC129 | Intended reproduction (matches to 1e-12). | Fine as a check. |
| P17 (fixed mean shape) | GC127 (number = volume + LNO fixes the uniform mode; static GR solution is a saddle) | Medium. The "missing physical reason for the extra constraint" is GC127's multiplier question. | Nonlinear continuation to 11.7% reaction. |
| P12–P14 (concentration, collapse) | GC75–84 (Skyrme knots are stabilised by the Skyrme term; stress excess radiates) | Low. Different model. | Scalar-model bounds. |
| P19–P20 (mass) | GC97, GC100 (contact-interaction solitons with EP test), GC101 | Low to medium. Mass from contacts was used before; generating the scale was not. | Spontaneous gap from zero bare mass. |

Nothing in GC159 duplicates GC147–158 directly, but none of it uses their lessons either.

## 6. Answers to the draft's questions for Claude

1. **Which GC147 stages ran?** Stage 0 and Stage 1 only ([Stage 1 note](../results/EX-GC147/EX-GC147_stage1_note.md):
   S1 and S2 failed and the frozen rule recommended stopping). PI closed both on 2026-12-13. The box-12 follow-up ran as
   a separate study, GC148. The draft is correct.
2. **Did a later study combine intrinsic transport with the P20–P21 mass question?** No (§3).
3. **Does the GC140–141 wording stay within the evidence?** Yes. GC140 "failed both numerical gates" is accurate, though
   both were construction-quality gates (incomplete Voronoi stars 11% vs 5%; longitudinal 1.0–1.2e-5 vs 1e-5) and all
   three scored forecasts passed. Saying "construction gates" would be clearer.
4. **Does GC158 stay within its evidence?** The numbers do; the sign is missing (C3).
5. **Does a prior result change the priorities?** Yes: GC96/97/100 (priority 1), GC122 B3 and GC127 (priority 2),
   GC132 s-scaling (priority 3), GC120 passes (priority 4). See §7.
6. **Results transferred between constructions without justification?** Three: (a) "regular lattice" dynamics (A) and
   "regular grid" convergence (B) are presented as one construction (C1); (b) the P20 gap uses an unsigned determinant
   while the CVM vacuum is PV-signed; (c) the decision paragraph's "regular-lattice dynamical calculations" are used to
   frame work on B, whose dynamics has never been computed.

## 7. Assessment of the proposed priorities

**"First use the archive"**: agreed. One fact helps: the GC147–158 records store the response numbers and seeds, not
the operators. Point sets are rebuilt deterministically from their recorded SeedSequence seeds (e.g. `seed()` in `src/exgc147_run.py`), so "missing in the archive"
usually means "needs a rebuild", which is cheap at boxes 4–6.

**Priority 1, mass and inertia.** Right question, but the draft should narrow it. Rest energy, inertia and clock
response agreeing was shown for supplied knots (GC96) and supplied contact solitons (GC97, GC100). What is open is
whether the *CVM's own signed vacuum* produces the interaction and the scale. Two cheap desk checks come first:
(i) does P20's per-cell attraction satisfy the GC99–101 counting rule (a contact spread over a d-simplex), and
(ii) does any interaction give a gap with the PV-signed determinant (P20 says the minimal one does not). Note also a
link the draft omits: in the CVM, 1/G is set by the vacuum masses in lattice units (GC116), so a generated mass scale
would also fix G. That makes priority 1 closer to the core mechanism goal than it looks.

**Priorities 2 and 3, sourcing and dynamics.** These are one question: does the vacuum impose the constraints?
GC122 B3 shows sourcing fails when the constraint is absent. GC127 shows the static solution is a saddle with the
clock as a multiplier. P17's missing mean-shape condition and P22–P23's "negative direction or constraint" are the
same issue. GC132 shows the constraint defect on construction A scales away ∝ s. I suggest merging them into one
priority with two routes:
- **Cheap route, construction A:** GC135's outlined s = 1/2 run at k = μ (L 28) confirms whether the growth rate ∝ s
  at the vacuum's own scale. If it does, the constraint sector is a continuum-limit property of the CVM and the
  sourcing question reduces to the nonlinear static problem with that constraint.
- **Ambitious route, construction B:** real-time dynamics on random events needs new machinery (B is Euclidean
  only). A desk feasibility note should come before any run.

**Priority 4, entropy.** Lowest priority, as in the draft. GC120's passes are the starting point. EX-GC159's own
criteria apply.

**Suggested order:** (1) fix the construction labels in the baseline (§3); (2) re-score or rerun P2d at boxes 4–5
with ±m pairing, a few cloud core-hours at most, to settle whether its bulk term survives; (3) compare P24's residual
with GC132's ρ_g and repeat P23/P24 at s = 1/2 if they are to be kept; (4) desk checks for priority 1; (5) the merged
constraint priority by the cheap route. Updating the paper for GC147–158 can run in parallel.

**Drift from the core goal.** The CORE GOAL is the mechanism of gravity. P7–P14 and parts of P19–P22 are screens in
toy models that do not use the CVM vacuum operator. They are useful, but the baseline should mark which results come
from the CVM's own vacuum and which come from a toy, so later studies do not cite a toy result as a CVM result.

## 8. Suggested wording for the decision paragraph

> Use construction B (exact-geodesic spinor operator, PV set paired ±m, fields light enough that m·a ≤ ~0.15) as the
> reference for coordinate freedom and for the induced response. The point set, random or regular, does not change
> the response (GC155). Use construction A (labelled DK/Whitney lattice with the spinor vertex, design A, LNO) for
> real-time dynamics and nonlinear static solutions, at s ≤ 1/2 where its lattice terms are small, until B has
> dynamics. Name the construction, regulator pairing and mass scale in every new comparison.

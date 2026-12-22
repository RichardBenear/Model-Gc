# EX-GC170 plan — replacing the regulators in the ring/twist model with a coupling in the vacuum's geometry

2026-12-22 · EXPLORATORY · Claude (design) · **PLANNING ONLY: nothing run, no forecasts frozen, no cap approved.**
Forecasts below are drafts; they are frozen only when Richard picks a stage and gives a cap. Our construction.

Origin: Richard, 2026-12-22 20:22 UTC: remove the regulator fields from the ring/twist model (EX-GC164-169), because
their effects are hard to quantify, and replace them with a coupling in the microscopic geometry of the vacuum.
Working hypothesis (Richard): **the vacuum has two coupled microscopic activities, internal circulation and geometric
deformation.** Richard said "yes, go ahead" (20:26 UTC) to writing four options up as concrete rules with a prior-work
check.

## Summary in plain language
1. **The ring part probably does not need the regulators at all.** On a lattice nothing is infinite, and EX-GC164
   already showed exactly (a closed formula) that the bare ring field alone always picks the mass-giving half-turn
   twist. In this model the light field's mass enters only as a magnitude, so the "odd-in-mass" problem that forced
   paired regulators elsewhere does not arise for it either. What the regulators actually did in EX-GC165-169 was
   change *how much* the reversed twist costs, and that is what created (and tuned) the bag. So the first desk check
   (Stage D0) asks: with the regulators removed, is the twist field still stable, and is there still a bag? My draft
   forecast is **no bag on rings of 10 sites or more**, which would show that the bag was a product of the regulators.
2. **The hard jobs of the regulators are on the gravity side**: cancelling the huge vacuum-energy terms, making the
   strength of gravity (G) independent of lattice details, and the ghost-free graviton test. Without them G is set by
   the lattice spacing (Sakharov's original picture, fine if the spacing is physical), and the vacuum energy still has
   to be subtracted by hand. None of the options below solves the cosmological-constant part; option 5 is the only
   one that addresses it at all.
3. Of the coordinator's four options, the **literal "twist = torsion" version is already ruled out by existing data**
   (the vacuum pins torsion to zero and would charge an order of magnitude or more for the twist, GC130/GC160). A
   **topological version survives and is the most attractive**: if the ring is a fermion's own rotation cycle, the
   half-turn twist comes free from the spinor sign under a full rotation. No energy, no selection, no regulator.
4. Two rival meanings of "the ring" exist: a loop of cells around a curvature hinge (option 2, ring length is a count,
   mass couples to curvature) or the cell's own deformation cycle, one cycle per tick (option 3). The equivalence
   principle decides between them, because EX-GC164 showed universal fall needs ring hops counted as **ticks**
   (weight N), not as spatial links (N squared). That favours option 3.
5. I add a fifth option that takes Richard's two-activity picture literally: **the deformation modes (bosons) and the
   circulation modes (fermions) are each other's regulators**, through supertrace sum rules. A first count matches
   (16 fermion components per 4D cell; 10 metric + 6 micro-rotation = 16 bosonic deformation components), but GC161
   warns that matching counts and masses is not enough for a regulator-independent G.

Recommended order: Stage D0 (cap 0.3 cloud core-h requested) and the zero-compute desk algebra for options 1b, 3 and 5
in parallel; then option 2 on existing random samples (about 0.2 core-h); option 4 last.

## 1. What the regulators did, job by job
| Job | Where it mattered | Needed in the ring sector? | Needed on the gravity side? |
|---|---|---|---|
| J1 Make the twist energy finite and pick a twist | GC164 | **No.** The twist-dependent energy is a convergent sum (closed form ln\|1 - r^n e^{i theta}\|^2, 0 < r < 1); light field alone picks pi for all n, t (GC164 F1, 18/18, exact) | - |
| J2 Cancel the odd-in-mass lattice term | GC152-153, GC163B (Wilson spinors on random points); GC164 (unpaired PV flip short rings) | **No for the light field**: P20's Whitney operator takes the chiral mass as \|mu\|^2, and mu_j = t(1 - e^{ik_j}) has no bare M whose sign could matter. The odd effect in GC164 came from the PV fields' own bare M | **Yes** for Wilson spinors on random substrates (GC153: the measured responses were mostly the odd term) |
| J3 Cancel the vacuum's a^-4 and a^-2 pieces (STr 1 = STr M^2 = STr M^4 = 0); fix G by regulator masses | GC85-90, GC112, GC118-119 | Only through the uniform vacuum constant, which LNO already subtracts | **Yes.** Without it G ~ a^2 / (number of species) set by the lattice spacing, and the vacuum constant ~ a^-4 must be subtracted (LNO, a choice) |
| J4 Ghost-free spin-2 below threshold | GC118, GC124-126 | - | **Yes**; any replacement must redo this test |
| J5 Size of the reversed-twist cost, hence the bag window | GC165-169 | It *created* the bag window (GC169: x0.8 no vacuum, x1.25 almost no bag) | - |

So in the ring sector the regulators were doing J5, a tuning, and nothing that needs replacing. On the gravity side
J2-J4 must be taken over by something before the regulators can go. That is a separate, larger programme; this plan
only touches it in option 5 and in the D0 readings.

## 2. Prior-work check
```
Prior-work check
- Question (one line): can a coupling between internal circulation (ring twist) and geometric deformation replace the
  Pauli-Villars regulators in the ring/twist model, and does the ring sector need regulators at all?
- Searches run: python tools/build_catalog.py --search torsion | Cosserat | micropolar | Berry | "geometric phase" |
  regulator | Pauli-Villars | "cell count" | coordination | "ring length" | twist | chiral | odd-in-mass |
  self-consistent | elastic; grep -ril "cosserat|micropolar|berry phase|wilczek|shapere|geometric phase|frame
  rotation|contorsion|spin connection" results spec archive docs review
  (no hits for Cosserat, micropolar, Berry, Wilczek-Shapere, coordination; frame/torsion hits listed below)
- Closest earlier studies:
  - EX-GC164: light ring field alone picks theta = pi exactly for all n, t; PV only suppress the twist energy; ring hops
    must have weight N (1.002), weight N^2 gives 2.005 (fails universal fall).
  - EX-GC165-169: the trapped-fermion bag exists only for rings 12-16 and only for the original regulator masses
    (x0.8: no vacuum; x1.25: ring 8 binds 0.18%); twist stiffness negative on rings 4/8 when PV are lighter than ring modes.
  - EX-GC130: the vacuum pins axial torsion to zero with a positive contact cost K_T = 0.025; free frame rotation
    lowers the cost (a lattice artefact, GC131: shrinks as s^1.5).
  - EX-GC160 / P26: torsion is short-range, no light mode; torsion-exchange feedback 1/8 of what a mass gap needs.
  - EX-GC161: bosonic frame excitations alone fail STr 1 = 0; equal mass/count balance (4 scalars + 1 Dirac) still
    leaves a nonzero signed curvature coefficient, so G stays cutoff-dependent.
  - EX-GC162: reuse the intrinsic Delaunay geometry; cell shape is a measured property of moving points; no law of
    motion yet.
  - EX-GC08/GC13: discrete belt trick; exchange and 2 pi rotation loops on cube frames.
  - EX-GC137/133E: random Poisson-Delaunay substrate has no uniform shape cost (graviton mass ~0).
- What is new here: the ring identified with a geometric object (rotation cycle, hinge loop or deformation cycle)
  instead of a supplied internal label; regulator-free ring vacuum; bosonic deformation modes as physical partners.
- Could existing data answer it? Partly: J1 (twist selection, finiteness) is already answered by GC164; option 1a
  (energetic torsion) is answered negatively by GC130 + GC164 numbers (section 4). Stiffness and bag without PV: no.
- Would the result change our direction? Yes. If the bag vanishes without regulators, the 164-169 line's particle was a
  regulator product and any particle must come from the geometry coupling; if the bag survives, the regulators can be
  dropped from the ring sector with no loss.
- Class: discovery (D0, options 1b, 2, 3, 5); refinement (option 4).
- Recommendation: run D0 and the desk algebra; drop option 1a.
```

## 3. Stage D0 — the cheapest first desk check: ring vacuum with no regulators
**Model.** Exactly GC166-169 (P20's flat Whitney 4D operator, ring hop mu_j = t(1 - e^{ik_j}), t = 0.5, spherical free
profile solver of GC167/168, counting weights of GC169), but the **light field only** (weight +1, M = 0): no PV fields,
no pairing. Rings n = 4, 6, 8, 10, 12, 14, 16, 18, 20, 24. Code: `src/exgc165.py`, `exgc166*.py`, `exgc167*.py`,
`exgc168.py`, `exgc169.py` with the field list cut to the light field (a flag, not new physics).

**Steps.**
- D0a (no run, existing data): twist selection and finiteness, from GC164 F1 and its closed form.
- D0b: uniform tables V(theta) on the GC167 theta grid; report V(0) - V(pi) and V''(pi) per ring site.
- D0c: twist stiffness Z(theta) (GC165 Stage 0 formula) at theta = pi, pi/2, pi/16 for every n.
- D0d: bag energy E(N)/(N m_inf), N = 1, 2, 4, 8 (8 = Pauli limit of the lowest level), free spherical profile.
- D0e (only if a bag exists): weight W = (dE/dN)/E with GC169's code.
- D0f (unscored reading): the same quantities for the GC166-169 set B with PV, from the committed tables, side by side.

**Draft forecasts (frozen only at go-ahead).**
- F1: V(theta) has its unique minimum at pi for every n (theorem; checks the code path).
- F2: Z(pi) > 0 for every n, including 4 and 8 (GC165/166's negative stiffness came from PV lighter than ring modes).
- F3: V(0) - V(pi) is larger without PV than with set B, for every n (PV only suppress or reverse it).
- F4 (main, moderate confidence): no N = 8 bag (E(8) < 8 m_inf (1 - 1e-3)) on rings n >= 10; any binding is on n <= 8.
  Basis: light field only is the infinite-regulator-mass limit, and GC169 found the bag disappears as regulators get
  heavier (x1.25: only ring 8, 0.18%).
- F5: if any bag exists, |W - 1| <= 0.02 (von Laue argument of GC169 does not involve the regulators).

**Gates.** G1 V tables reproduce GC164's light-field Delta(pi) to 1e-6 relative; G2 Z at two quadrature orders 1e-3;
G3 the GC167 recompute path on one bag point (1%); G4 any bag optimum away from the profile clamps, otherwise unresolved.

**Cost.** One field instead of seven (light + three paired PV), so about 1/7 of GC167/168's table cost: estimate
0.1-0.2 cloud core-h. **Cap requested: 0.3 cloud core-h**, own stop at 0.25.

**What D0 can and cannot say.** It settles whether the ring sector, and the bag, need the regulators. It says nothing
about J2-J4 on the gravity side.

## 4. The options as concrete counted-lattice rules
Notation: cell c of the 4D (Euclidean) substrate, counted lapse N, spinor (Whitney-form) fermion field psi with 16
components per cell, ring of n states with hop t and twist theta, ring mass of mode j: 2t |sin(k_j / 2)|,
k_j = (2 pi j + theta)/n. "Deformation" = the cell's metric (10 components per 4D cell) and, in the Cosserat versions,
a micro-rotation (6 components, an SO(4) frame rotation relative to the frame the geometry induces).

### Option 1 — the twist is a geometric rotation (Cosserat)
**1a, energetic (twist = integrated axial torsion).** Rule: theta(c) = loop integral of the axial torsion b around the
ring, with the vacuum's own torsion cost K_T b^2 / 2 per cell (GC130).
*Existing data already decide it.* If theta = pi needs b ~ pi / n over the ring, GC130's K_T = 0.0248 costs
~5e-4 per cell at n = 16 and ~1.2e-4 at n = 32, against GC164's light-field twist gain per cell
(n x Delta) of 3.8e-5 and 2.3e-6. The twist is 13-50 times too expensive, and torsion has no light mode (GC160).
**Recommendation: drop 1a.**

**1b, topological (the ring is the fermion's own rotation cycle).** Rule: each cell carries a director axis e_c (part of
its frame). The n ring states are the n rotations by 2 pi j / n about e_c. A ring hop applies the spinor rotation
U = exp(-i (pi / n) sigma . e_c) (half-angle rule). After n hops U^n = exp(-i pi sigma . e_c) = -1: **theta = pi is
the spinor sign under a 2 pi rotation**, not a vacuum choice. Chiral coupling: the hop direction around the ring is
locked to the spin projection on e_c (circulation = spin), so circulation and frame are one object.
- Takes over J1 and J5 completely (no selection energy, so no tuned window); J2-J4 untouched.
- Coupling to deformation: e_c is a field. Its gradients and its rotation relative to the induced frame are the
  Cosserat micro-rotation. A fermion's ring energy depends on e_c only through how ring hops between neighbouring cells
  connect (spin transport, GC139's construction), which gives a fermion-frame coupling with no free parameter.
- Mass m = 2t sin(pi / 2n), uniform. A localized particle then needs n or t to vary in space (options 2-4); the GC165
  bag mechanism (reversed twist) is gone, because theta = pi is no longer a field that can be reversed.
- Catches: n and t remain inputs here; spin-statistics is assumed (spinor fields), not derived (GC161 point 1).
- Desk test T1 (algebra, seconds): confirm U^n = -1 for the Whitney 16-component representation (the 4 "taste" copies
  must rotate as spinors too, or the sign is 16 x (+-1) mixed); work out how a ring hop is counted (one tick or one
  link) under GC128's "one event = one unit of proper 4-volume". GC164 F5 requires weight N.

### Option 2 — the ring length comes from the substrate (hinge loop)
Rule: the ring of a hinge h (a triangle of the 4D Poisson-Delaunay complex, the object that carries curvature in Regge
calculus) is the loop of the n_h 4-simplices around it. Ring hop = spinor transport across each shared tetrahedron
(GC139 transport, already built). Holonomy around the loop: theta_h = pi (spinor sign, option 1b) + epsilon_h / 2,
where epsilon_h = 2 pi - (sum of dihedral angles at h) is the Regge deficit angle.
- n_h is a count: about 4.8 in flat 4D from the regular-simplex angle (2 pi / arccos(1/4)); about 5.2 tetrahedra per
  edge in 3D Poisson-Delaunay (literature value). It varies from hinge to hinge, so the masses spread unless something
  locks n. **To be measured, not assumed.**
- **Curvature couples to the fermion mass with nothing added**: the lightest mode's mass is
  2t sin((pi - |epsilon_h| / 2) / 2n_h), lowered by any deficit angle. Fermions would lower their energy where
  |epsilon| is large: a matter-curvature coupling (a candidate for open question 2), but even in epsilon at leading
  order, so not the linear Einstein source. Flag and test.
- Catches: (i) n ~ 5 gives masses of order the lattice scale (m ~ 0.6 t): a hierarchy problem; a light particle needs
  long rings, which random hinges do not give. (ii) Counting: ring hops cross spatial cells, so they probably carry
  link-type weight (N^2) for space-like hinges, which GC164 F5 says breaks universal fall by a factor 2; hinges whose
  normal plane contains time are mixed. (iii) Takes over J1 and J5; J2-J4 untouched.
- Desk test T2 (existing GC137/GC139 4D samples, about 0.2 cloud core-h): distribution of n_h and epsilon_h in flat
  samples; implied mass spectrum; counting weight of a hinge loop under rule U for space-like, time-like and mixed
  hinges; sign of the curvature coupling.

### Option 3 — the twist is a geometric (Berry / Wilczek-Shapere) phase of a deformation cycle
Rule: each cell's shape (its traceless strain, 9 components in 4D) runs once around a closed loop per counted tick. The
n ring states are n phases of that cycle (the ring *is* the cell's clock). A spinor carried adiabatically around the
loop picks up the holonomy of the frame rotation the shape cycle induces (half-angle rule). theta = that holonomy:
quantized by the loop's winding for loops that rotate the principal axes by multiples of pi (a planar shear loop
rotates the axes by pi per turn, spinor phase pi/2 per turn, so theta = pi needs two turns; to verify in T3), and continuous for
general loops, where the GC164 vacuum then selects pi and fixes the loop amplitude.
- **Equivalence principle comes out right by construction**: ring hops are ticks, so they carry weight N, the weight
  GC164 F5 found necessary (1.002), with no rule chosen for the purpose.
- This is Richard's hypothesis in its most literal form: the circulation is the memory of the deformation, not a
  separate field.
- On the random substrate a uniform shape change costs nothing (GC137), so the loop amplitude is not held by elasticity
  at the uniform level, only by gradients. That favours the quantized (topological) loops.
- Catches: needs real-time cycles in what has been a static Euclidean vacuum (GC162: no law of motion yet); the
  winding is an input unless a selection rule is found; J2-J4 untouched.
- Desk test T3 (algebra, seconds): spinor holonomy for shear loops in 2D, 3D and 4D (exact, closed form); which
  windings give theta = pi; whether a loop amplitude is selected when the GC164 V(theta) is added to the gradient cost.

### Option 4 — circulation and elasticity balance each other (radion-type)
Rule: ring circumference L = n / t becomes a variable per cell (a "radion"). Energy per cell
E(L) = [ring vacuum at theta = pi, ~ -c / L^4, pulls L down] + [theta-independent tower energy, grows with n] +
[elastic cost of the cell deformation that L stands for].
- Known continuum result (Appelquist-Chodos 1983; Scherk-Schwarz): antiperiodic fermions plus periodic bosons give a
  Casimir energy that **shrinks the circle**; stabilizing it needs an extra ingredient (a bulk field or flux). So the
  draft forecast is: the vacuum alone gives no minimum above the lattice scale; a balance needs a deformation
  stiffness, which is a new knob unless it is itself induced.
- Takes over J5 only if the stiffness is induced; otherwise it trades the regulator knob for an elastic knob.
- Desk test T4 (D0's code, minutes): total ring-vacuum energy per cell versus n at fixed t and versus t at fixed n,
  light field only, with LNO; is there any interior minimum?

### Option 5 — the two activities regulate each other (new; Claude)
Rule: the vacuum's fluctuating content per cell is the fermionic circulation modes (ring tower, statistics weight -1)
**plus** the bosonic deformation modes (metric and micro-rotation, weight +1), with the deformation modes given the
same ring structure (option 3: one cycle per tick), so they too form a tower. Require the supertrace sum rules
STr 1 = STr M^2 = STr M^4 = 0 between the two towers, replacing the PV fields with physical partners.
- First count: 16 fermion components per cell (Whitney forms, 2^4) versus 10 metric + 6 micro-rotation = 16 bosonic
  components. STr 1 = 0 holds per ring site. **A coincidence until a rule makes these modes propagate.**
- STr M^2 = 0 and STr M^4 = 0 then become conditions tying the deformation stiffness to the ring hop t (and possibly
  fixing n): the geometry coupling would *set* parameters that were inputs.
- Addresses J3 and J4 (physical, positive-norm partners: no ghost from them), and possibly J2 if the boson tower
  supplies the opposite-sign mass pattern; this must be computed, not assumed.
- Catches (GC161): matching counts and masses still leaves the signed curvature coefficient (4 scalars + 1 Dirac: +1),
  so G stays set by the lattice spacing unless that sum also vanishes; bosonic modes alone fail. The micro-rotation's
  statistics and propagation are assumptions.
- Desk test T5 (algebra, no compute): count and statistics of the deformation tower; the three sum rules and the
  signed curvature sum (Visser's table, as in GC161) as functions of n, t and the deformation stiffness; does any
  solution exist with all modes positive-norm?

## 5. Comparison and recommended order
| Option | Removes J5 (tuned bag)? | Helps J2-J4? | Fixes n or t? | EP (ring weight N)? | Main risk | First test, cost |
|---|---|---|---|---|---|---|
| D0 no regulators | tests it | no | no | yes (as GC169) | none; may show bag was a PV product | D0, <= 0.3 core-h |
| 1a torsion energy | - | no | no | - | 13-50x too costly (GC130) | already answered: drop |
| 1b rotation cycle | yes (theta = pi free) | no | no | to derive | spinor sign for all 16 components | T1, algebra |
| 2 hinge loop | yes | no | n counted (spread) | probably N^2: risk | Planck-scale masses; EP factor 2 | T2, ~0.2 core-h |
| 3 deformation cycle | yes | no | winding input | **yes by construction** | needs dynamics (GC162) | T3, algebra |
| 4 radion balance | only if stiffness induced | no | L, if stable | as 3 | Casimir collapse | T4, minutes |
| 5 mutual regulators | yes | **yes, J3/J4 possibly J2** | possibly t and n | as 3 | GC161 curvature sum | T5, algebra |

Recommended: D0 (needs go-ahead and the 0.3 cap) and T1, T3, T5 (desk algebra, no compute) first. They decide whether
the regulator-free ring line is worth building and which meaning of "ring" to take. Then T2 if option 2 is still in
play, T4 last. A combined candidate rule, if the desk steps pass, would be: **each cell's frame rotation cycle is the
fermion's ring (theta = pi from spin, 1b), the cycle is the cell's tick (3, so the EP holds), and the deformation tower
supplies the bosonic partners that replace the regulators (5).**

## 6. Not claimed
No option here removes the cosmological-constant subtraction (LNO stays a choice). None yet supplies a localized
particle; removing the reversed-twist bag (1b, 3) removes the only particle the 164-169 line found, so a new
localization mechanism (spatially varying n, t or winding) would be needed. The numbers in section 4 (n_h, the option 1a
estimate) are rough desk figures, to be measured before any are relied on.

## 7. Stage D0 frozen pre-run specification (2026-12-22, before any D0 record)
Go-ahead: Richard, 2026-12-22 20:40 UTC, "go ahead with D0". Cap: the 0.3 cloud core-h requested in section 3 (no other
cap named); own stop 0.27. Claude runs all roles. These items supersede the draft wording in section 3 where they differ.

**Engine.** `src/exgc170_d0.py` reuses the GC166/167/168 engines with the field list replaced by the light field only
(weight +1, M = 0; no PV, no pairing). t = 0.5. Z table on GC166's 11-point theta grid (pi ... pi/64), Grid(128, 32);
V on 257 points in [0, pi], GC165 grid4; GC167 spherical free-profile Bag (19 nodes, clamp pi/64), GC168 Fermi starts.

**Rings.** Tables (D0b, D0c): n = 4, 6, 8, 10, 12, 14, 16, 18, 20, 24. Bag searches (D0d), to fit the cap: n = 4, 6, 8,
10, 12, 16, 20. Job order per ring: N = 8 at rho = 0.868 (GC167's exact-slab x curvature factor for the gradient energy,
the more binding-friendly value; measured with PV, used here as a reading) then N = 8 at rho = 1 (gradient expansion,
main) **only if** rho 0.868 binds; N = 4 at the binding rho only if N = 8 binds. A search runs only on rings whose vacuum
passes GC168's check (V(0) > V(pi), V''(pi) > 0, Z(pi) > 0, minimum at pi).

**Frozen forecasts.**
- F1: V(theta) minimum at pi (last grid point) on all 10 rings.
- F2: Z(pi) > 0 on all 10 rings.
- F3: V(0) - V(pi) larger than GC166-168's set B value on every ring where both exist (n 4, 8, 12, 14, 16, 18, 20, 24;
  set B entries for 4/8 are negative).
- F4 (main): no N = 8 bag (ratio < 1 - 1e-3) at rho 0.868 or rho 1 on any searched ring with n >= 10.
- F5: if any bag exists, |W - 1| <= 0.02 with GC169's weight code (run only then; otherwise "not applicable").

**Gates.** G1: light-field V(0) - V(pi) from the closed form vs GC164's explicit mode-sum path (`exgc164.V_field`, own
grid) <= 1e-5 relative, all 10 rings. G2: Pi(0) vs finite-difference V''(theta) at theta = pi and pi/2 <= 1e-4 relative
(n 4, 12, 24). G3: Z(pi) at Grid(128, 32) vs Grid(192, 48) <= 1e-3 relative (n 4, 12, 24). G4: every bag optimum
reported with its node values; if the centre node sits on the clamp pi/64 the point is "clamped" (reported, not
re-scored). **Recompute** (`src/exgc170_d0_recompute.py`): for the best N = 8 point of 3 rings (the bound ones if any),
B from committed node values with a different spline, Simpson integration and the shooting level solver (GC168 path).

## 8. Options 2 and 4 frozen pre-run specification (2026-12-22, before any record)
Go-ahead: Richard, 2026-12-22 21:28 UTC, "go ahead" (to "the curvature-loop option on existing random samples (about
0.2 core-hours) and the balance option"). Cap 0.3 cloud core-h for both together; own stop 0.25. Code
`src/exgc170_t2t4.py`, record `results/EX-GC170/t2t4.json`.

**T2 (option 2, hinge loops).** Fresh Poisson samples (numpy seed 20261222), Delaunay by scipy/qhull, not the GC137
periodic builder (a deviation from section 4's "existing samples": the hinge count needs only the complex, and qhull is
cheaper). Interior hinges only: every simplex around them lies at least 2 mean spacings from the box faces.
- 3D: 20,000 points in a unit-density cube; hinges are edges; n_h = tetrahedra around an edge.
- 4D: 20,000 points in a unit-density hypercube; hinges are triangles; n_h = 4-simplices around a triangle.
- Curved: 4,000 points uniform on S^3 of radius r = 1, convex hull = a triangulated 3-sphere (flat chordal
  tetrahedra); hinges are edges; deficit eps_h = 2 pi - sum of dihedral angles.
- Report distributions of n_h, implied lightest ring masses 2t sin((pi - |eps|/2)/(2 n_h)) at t = 0.5, deficit
  statistics.
Forecasts:
- T2-F1 (gate): 3D mean tetrahedra per edge = 5.228 +- 0.05 (Poisson-Delaunay value 6 x (24 pi^2/35) / (1 + 24 pi^2/35)).
- T2-F2: 4D mean 4-simplices per triangle in [4.7, 5.3].
- T2-F3 (gate): flat samples have |eps_h| <= 1e-9 on every interior hinge.
- T2-F4: on S^3, sum_h eps_h l_h (Regge) = 6 pi^2 r within 3%, and the mean deficit is positive.
- T2-F5: the spread of n_h dominates the mass spread: the standard deviation of ln(mass) from n_h alone is at least
  10 times that from eps on S^3 at r = 1 with 4,000 points.

**T4 (option 4, balance).** Light field only, GC164 explicit mode sum `exgc164.V_field`, nodes3(48), full vacuum energy
per 4D cell E = n x V_field (no subtraction). (a) fixed n = 12, t in 0.05 ... 2 (40 log-spaced values): E(t).
(b) fixed t = 0.5, n = 2 ... 32: E(n) and the per-site e(n) = E/n.
Forecasts:
- T4-F1: E(t) at fixed n is monotonic decreasing in t (no interior minimum): the ring shrinks to the lattice scale.
- T4-F2: E(n) at fixed t is monotonic (no interior minimum in n).
- T4-F3: e(n) - e(32) at theta = pi is negative for every n < 32 (antiperiodic Casimir pulls the ring smaller per site).

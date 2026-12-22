# EX-GC171 plan — a true spinor riding its cell's shape cycle (the combined rotation + deformation rule)

2026-12-22 · EXPLORATORY · Claude (design) · **PLANNING ONLY: nothing run, forecasts are drafts, no cap approved.**
They are frozen only when Richard gives a go-ahead and a cap. Our construction.

Origin: EX-GC170 (all stages PI CLOSED 2026-12-22). Of five ways to replace the ring/twist model's regulators with a
vacuum-geometry coupling, one survived: the rotation route (1b), which needs true spinors, combined with the
deformation-cycle route (3), in its topological form. Richard, 21:42 UTC: "What are you proposing to combine?";
21:46 UTC: "yes, write that up".

## Summary in plain language
Every cell's shape runs through a cycle once per tick, going twice around the round shape. That cycle is the ring.
A true spin-1/2 fermion rides along with the cell's shape axes. After one tick the axes have turned 360 degrees and
the spinor has flipped sign. That sign flip is the half-turn twist that gives the fermion its mass, and because the
ring is a tick its hops count like ticks, which is what universal fall needs. This plan asks whether that picture
survives being written as a real operator. The danger is a new one: while the axes turn, the spinor is rotated
relative to the lattice directions, so the ring could mix with motion through space and spoil the particle's
relativistic behaviour (the same speed in every direction, energy^2 = mass^2 + momentum^2). Writing the plan I found
that if the spinor takes its steps through space in the turned frame (the literal reading of "riding"), a change of
variables removes the turning entirely and leaves exactly the GC164 ring with a sign flip: no mixing at all. Stage A
checks that with exact numbers, in minutes, and measures how much mixing the other reading has. Stage A also asks whether the vacuum prefers winding twice to winding once or not at
all; if it does, the winding stops being an input. A localized particle (Stage B) is described only; it needs its
own go-ahead.

## The rule (Stage A)
- **4D matter:** flat Wilson-Dirac fermion, 4 spinor components, Wilson r = +1 (main) and r = -1 (diagnostic), on the
  labelled hypercubic lattice. No tastes, no form field (EX-GC170 T1: forms give the massless twist), no
  Pauli-Villars fields (EX-GC170 D0: the ring sector does not need them).
- **Ring = shape cycle:** n ring sites j = 0 ... n-1 are n phases of the cell's traceless shear in one plane (the
  (1,2) plane; main case), strain e_j = eps (cos(w phi_j), sin(w phi_j)), phi_j = 2 pi j / n, winding w in
  {0, 1, 2, 3}. The principal axes at phase j are turned by R_j = rotation by w phi_j / 2 in that plane (EX-GC170 T3).
  w = 0 means a shape cycle that does not go around the round shape (axes fixed).
- **Riding:** the spinor follows the axes, so the ring hop from phase j to j+1 carries the spin lift
  U_j = S(R_{j+1}) S(R_j)^-1 = exp(-(w pi / 2n) g1 g2), continuous lift (product over the ring: exp(-w pi g1 g2 / 2)
  = +1, +-i per spin pair, -1, -+i for w = 0, 1, 2, 3).
- **Ring term:** EX-GC164's deconstructed ring hop with the link phase replaced by U_j, kept chiral:
  t [ psibar_j psi_j - psibar_j (P_L U_j) psi_{j+1} - psibar_{j+1} (P_R U_j^-1) psi_j ] (U_j commutes with g5 and with
  the chiral projectors, since g1 g2 does). t = 0.5 as in EX-GC166-170.
- **Two readings of where the spinor's frame lives** (both computed):
  (i) *ring-only:* the 4D hops use the lattice gamma matrices at every ring site; U_j acts only along the ring.
  (ii) *co-rotating:* at ring site j the 4D hops use S_j g_mu S_j^-1, so the spinor's hops through space are taken in
  the turned frame. This is what "the spinor rides with the axes" means literally.
  Desk fact (worked out while writing this plan; A3 checks it): reading (ii) is gauge-equivalent, by psi_j -> S_j^-1
  psi_j, to the lattice gammas with every ring link trivial except one, which carries the holonomy. For w = 2 that is
  the central element -1, so (ii) is **exactly** EX-GC164's theta = pi ring with a Wilson-Dirac fermion: no mixing with
  motion through space at any p. Reading (i) is gauge-equivalent to turned gammas with a trivial ring, so it is the
  reading that can mix the ring with motion (a spin-orbit-type coupling).
- **Counting (EP):** mass and ring hop weight N (on-site, one tick each: the ring is the tick), spatial hops N^2,
  Euclidean time unweighted, as in EX-GC169.

## Stage A steps (all at p in the Brillouin zone, matrices of size 4n)
- A1 holonomy: product of the U_j around the ring for w = 0..3 and n = 3 ... 24.
- A2 rest mass: lowest singular value of D(p = 0) for each w, n; compare with 2t |sin((2 pi j + theta)/2n)|.
- A3 dispersion and isotropy: lowest |D(p)| for small p along (1,0,0,0) (in the shear plane), (0,0,1,0) (out of it),
  (1,1,0,0)/sqrt2 and (0,0,0,1) (Euclidean time), p = 0.01 ... 0.08; fit E^2 = m^2 + c^2 p^2 per direction. Readings
  (i) and (ii).
- A4 vacuum winding selection: vacuum energy per 4D cell per ring site, -(1/n) <ln det D(p)^dag D(p)> over a 4D grid,
  for w = 0..3, both readings, r = +1 and -1. (For w = 1, 3 the holonomy -+g1 g2 is not central, so even reading (ii)
  keeps a spin-dependent twist that couples to in-plane motion.)
- A5 equivalence principle: with the counting weights, d(rest energy)/dN over the rest energy, for w = 2.

## Draft forecasts (frozen only at go-ahead)
- A1-F1 (exact): products are +1, +-i (spin-split), -1, -+i for w = 0, 1, 2, 3, to 1e-12, for every n >= 3.
- A2-F2 (exact): for w = 2 the rest mass is 2t sin(pi/2n) (both readings, both r), to 1e-10.
- A3-F3: reading (ii), w = 2: the dispersion equals the Wilson-Dirac fermion's with mass 2t sin(pi/2n) at every
  sampled p (to 1e-10, the gauge equivalence above), so c = 1 at small p in all four directions as for Wilson-Dirac.
- A3-F3b (main, low confidence): reading (i), w = 2: the in-plane and out-of-plane small-p speeds differ by more than
  1% for n <= 8 and by less than 1% for n >= 16 (mixing shrinking like 1/n^2). Either way, (ii) is the reading to keep
  if it passes.
- A4-F4: V(w = 2) < V(w = 1) = V(w = 3) < V(w = 0) for r = +1 at every n (the D0 ordering V(pi) < V(pi/2) < V(0)
  carried over). If this holds, the vacuum selects winding 2 among 0-3 and the winding stops being an input.
  For r = -1 report only (odd-in-mass sign effects are expected on short rings, GC164).
- A5-F5: weight ratio 1 within 1% at n = 12 and 24, w = 2 (GC164 F5 gave 1.0024 for the same counting).
- Gates: G1 t = 0 reproduces the flat Wilson-Dirac spectrum to 1e-12; G2 4D grid 12^4 vs 16^4 on A4 differences
  to 2% (below that, report "unresolved"); G3 a separate path for reading (ii) (the gauge-fixed ring, diagonalised into
  ring phases in closed form) agrees with the matrix path to 1e-9.

## Cost
Matrices of size 4n <= 96 (n up to 24); A4 needs about 65,000 momenta x 4 windings x 2 r x a few n. Estimate 0.1-0.2 cloud core-h.
**Cap to request: 0.3 cloud core-h**, own stop 0.25.

## Stage B (described, not requested): a localized particle
If Stage A passes, the natural particle is a region where the shape cycle winds once instead of twice. There the
fermion's twist is +-pi/2 and its mass about half (2t sin(pi/4n)), so fermions are drawn into the region, as in the
GC165 bag. The difference is that the winding cannot change smoothly. A boundary between winding 1 and winding 2
must pass through a cell whose shape cycle crosses the round shape: a topological defect line. That could make the
object stable for topological reasons rather than by a tuned balance (the GC169 failure), and it ties back to GC13
(360-degree rotation = exchange sign for knots). It also needs the shape cycle's own energy cost, which no study has
computed. That cost would be an input unless a rule fixes it. Stage B gets its own plan.

## Not claimed
Stage A works on a flat, labelled lattice with a prescribed, uniform shape cycle. It does not derive the shape cycle
from any dynamics (GC162: no law of motion yet), it does not fix n or t, and it does not touch the regulators'
gravity-side jobs (vacuum energy, G, ghost test). A pass would show that the combined rule is consistent and, if
A4 holds, that the vacuum chooses its winding; it would not yet be a particle.

## Prior-work check
```
Prior-work check
- Question (one line): does a true spinor that rides its cell's winding-2 shape cycle (the ring) get the half-turn
  twist, a relativistic and isotropic dispersion, universal fall, and a vacuum-selected winding, with no regulators?
- Searches run: python tools/build_catalog.py --search spinor | "spin lift" | "spin connection" | Wilson-Dirac |
  winding | "frame transport" | taste | staggered (and the EX-GC170 searches: torsion, Cosserat, Berry, twist,
  ring length, regulator)
- Closest earlier studies:
  - EX-GC170 (D0, T1-T5, PI CLOSED): ring needs no regulators; forms give theta = 0 under rotation, spinors pi;
    winding-2 shape cycles give pi topologically; options 1a, 2, 4, 5 dropped.
  - EX-GC164: twist pi from the vacuum; ring hops must count as one tick (1.0024) not a link (2.005).
  - EX-GC48: one Wilson-Dirac fermion is relativistic dust under the counting rules (inertia = E/c^2).
  - EX-GC118, EX-GC136-141: spinor vacuum with frames and spin connection read off the geometry (PV-regulated);
    random 2D substrate gives the exact Dirac fermion; frames are physically redundant locally.
  - EX-GC130/131: a frame rotation relative to the lattice costs a lattice-artefact mass term (shrinks as s^1.5).
  - EX-GC13: 360-degree rotation and exchange are the same loop class for lattice knots (fermion sign).
- What is new here: the ring is the spinor's own rotation history through a shape cycle; spin-orbit mixing between
  the ring and 4D motion (reading i); vacuum selection of the winding.
- Could existing data answer it? Partly: A1 and A2 follow from EX-GC170 T1/T3 algebra; A3-A5 no.
- Would the result change our direction? Yes. A pass with A4 makes "winding-2 shape cycle" the working rule for
  mass, with the winding chosen by the vacuum, and opens Stage B (a topologically protected particle). A failure of
  A3-F3 would mean the gauge argument is wrong (a bug or a flaw in the rule); a failure of A4 leaves the winding an input.
- Class: discovery (screen). Recommendation: run Stage A.
```

## Stage A frozen pre-run specification (2026-12-22, before any record)
Go-ahead: Richard, 2026-12-22 21:55 UTC, "go ahead and cap at 0.4 ch". **Cap 0.4 cloud core-h**, own stop 0.35.
Claude runs all roles. Code `src/exgc171.py`; records `results/EX-GC171/`. Where this section differs from the drafts
above, this section governs.

**Operator at 4D momentum p (labelled lattice, Euclidean), ring sites j = 0..n-1, 4 spinor components.**
D4(p) = sum_mu i g_mu sin p_mu + r sum_mu (1 - cos p_mu) (Hermitian Euclidean gammas, g5 = g1 g2 g3 g4).
Reading (ii) uses g_mu -> S_j g_mu S_j^-1 at site j, S_j = exp(-(w pi j / 2n) g1 g2); reading (i) uses g_mu everywhere.
Ring term (M psi)_j = t psi_j - t P_R U psi_{j+1} - t P_L U^-1 psi_{j-1}, U = exp(-(w pi / 2n) g1 g2) on every link
including the wrap link (holonomy U^n), P_R,L = (1 +- g5)/2. For a scalar U this is EX-GC164's chiral mass
mu P_R + mu* P_L, mu = t(1 - e^{i kappa}). D = D4 + M (size 4n). t = 0.5; r = +1 main, r = -1 diagnostic.
Vacuum energy per 4D cell per ring site V = -(1/2n) <ln det D^dag D>_p on an L^4 midpoint grid (no Pauli-Villars).

**Steps and frozen forecasts.**
- A1-F1: U^n = +1, -g1 g2 (eigenvalues +-i), -1, +g1 g2 for w = 0, 1, 2, 3, to 1e-12, n = 3 ... 24.
- A2-F2: w = 2, both readings, both r: smallest singular value of D(0) = 2t sin(pi/2n) to 1e-10, n = 3 ... 24.
- A3-F3: reading (ii), w = 2, n = 4, 8, 12, 16, 24: smallest singular value of D(p) equals the closed form
  min_j sqrt( sum sin^2 p + (W(p) + Re mu_j)^2 + (Im mu_j)^2 ), kappa_j = (2 pi j + pi)/n, to 1e-10, at p = s d for
  s = 0.01, 0.02, 0.04, 0.08 and d in {(1,0,0,0) in the shear plane, (0,0,1,0) out of it, (1,1,0,0)/sqrt2, (0,0,0,1)}.
  Small-p slope c^2 = (sigma(s)^2 - sigma(0)^2)/s^2 by Richardson from s = 0.01, 0.02: in-plane and out-of-plane
  equal to 1e-6 (lattice baseline c^2 = 1 + r Re mu_0, the known O(m) Wilson correction, GC48).
- A3-F3b (low confidence): reading (i), w = 2: anisotropy |c^2_in - c^2_out| / c^2_out > 1% for n = 4, 8 and < 1% for
  n = 16, 24.
- A4-F4: r = +1, both readings, n = 4, 8, 12, grid L = 12: V(w=2) < V(w=1) and V(w=3) < V(w=0). Also reported:
  V(w=1) vs V(w=3), and r = -1 (not scored).
- A5-F5: reading (ii), w = 2, r = +1, n = 12 and 24: rest energy E(N) from the pole of D at p = (0,0,0, iE) with mass
  and ring terms weighted N (time hop unweighted); d ln E / d ln N = 1 within 1% (central difference, N = 1 +- 0.01).
  Diagnostic (not scored): ring hop weighted N^2 instead.
- Gates: G1 t = 0, w = 0 reproduces the flat Wilson-Dirac spectrum (closed form, every ring site) to 1e-12 at 20
  random p; G2 A4 differences V(w) - V(0) at L = 12 vs L = 16 for n = 8 within 2% (otherwise "unresolved"); G3 is
  A3-F3 itself (matrix path vs closed form) plus the A5 pole from the matrix path vs closed form to 1e-8.

## Stage A2 (re-run with the consistent reading) frozen pre-run specification (2026-12-22, before any A2 record)
Go-ahead: Richard, 2026-12-22 22:06 UTC, "yes, go ahead with the re-run" (to "a short frozen re-run with the
corrected rule and a finer grid for the winding-2 margin, under 0.1 core-hours"). **Cap 0.1 cloud core-h.** This
registers reading (ii'), which was found post hoc in Stage A, so R1 and R3 are confirmations of already seen
numbers, chosen on purpose. R2 and R4 are new.

Reading (ii'): at ring site j the 4D gammas are S_j^-1 g_mu S_j; everything else as in the Stage A frozen section.
For w = 0 and 2 this is gauge-equal to the scalar ring with theta = 0 and pi, whose 4D Wilson-Dirac vacuum has the
closed form V(theta) = const - (2/n) < ln(1 - 2 q cos theta + q^2) >_p, with q = rho^n,
rho = (A - sqrt(A^2 - B^2))/B, A = sum sin^2 p + (W + t)^2 + t^2, B = 2t(W + t), W = r sum (1 - cos p). The average
uses Gauss-Legendre in each of the 4 directions with the p = pi u^2 map (EX-GC164's), orders 32 and 48.
Code `src/exgc171_a2.py`, record `results/EX-GC171/exgc171_A2.json`.
- R1 (confirmation): w = 2 dispersion equals the closed form to 1e-10 at Stage A's 16 momenta, n 4/8/12/16/24;
  in-plane and out-of-plane c^2 equal to 1e-6.
- R2 (main): V(pi) - V(0) from the closed form is negative for n = 4, 8, 12, 16, 24 and r = +1, -1, with orders 32
  and 48 agreeing within 1% (gate GA; otherwise "unresolved").
- R3 (confirmation): matrix path, L = 12: V(1) = V(3) (to 1e-10) and both > V(0), n 4/8/12, r = +1.
- R4: the matrix midpoint values of V(2) - V(0) at L = 12, 16, 20 (n 4, 8, 12, r = +1) move monotonically toward the
  closed-form value, and the L = 20 value is within 50% of it.
- Reported: V(1) - V(0) at L = 12/16/20 (convergence), and how V(pi) - V(0) scales with n.

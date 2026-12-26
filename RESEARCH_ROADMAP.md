# Research roadmap

**Read this first (five minutes).** Then search [`RESEARCH_CATALOG.csv`](RESEARCH_CATALOG.csv) before proposing any
run, and use [`CVM_research_status.md`](CVM_research_status.md) for the evidence behind each finding.
Last updated 2026-12-24 (Claude, EX-GC179 uniform sector). Update this page whenever a priority, an active study or a
deferral changes. Keep it to one page: details belong in the catalog, the status document or the study notes.

## The goal
Find the **mechanism** of gravity (Richard, 2026-11-25): what discrete rules for spacetime and the fields that make
particles cause matter to "curve spacetime", or show that curvature is a summary of something more basic. Model G,
Model Gc and the Counted-Vacuum Model (CVM) are steps toward that. All are our construction. Flag work that drifts
from this goal.

## Where we are, in one paragraph
Conserved sourcing gives 1/r fields and inverse-square pull (MG195). Counting events gives the weak-field metric and
light bending (GC37B). With no gravity action put in, the vacuum of counted lattice matter (the CVM) induces an
attractive, Einstein-like response: one Newton constant for static and tensor parts, light-speed tensor waves, no
ghost below the regulator threshold, and knot-knot forces forecast in advance (GC90-GC135). On a random
Poisson-Delaunay substrate built intrinsically, the lattice's spurious graviton-mass (uniform shape) term disappears
and the vacuum does not care how points are labelled (GC133D/E, GC137, GC140, GC141). What is **not** shown: where
matter and its mass come from, why the geometry must respond to matter (sourcing with stable dynamics), and a
microscopic rule that fixes the geometry rather than assuming one.

## Settled enough to build on (do not re-test without a new reason)
| Finding | Main evidence | Strength |
|---|---|---|
| Random Poisson-Delaunay geometry shows no extensive graviton-mass / uniform-shear term, within tested precision (a bound for the tested constructions and regulators, not proof of exactly zero) | GC133D (2+1D), GC133E (4D Hodge), **GC137 (4D spinors, 0.4% of grid, consistent with 0)**, GC151 (spacing reintroduces it) | Strong |
| The intrinsic random spinor vacuum is invariant under coordinate relabelling (tested cases) | GC141, GC139 | Demonstrated in tested cases |
| Counted vacuum gives one G and EH-form derivative terms on the labelled lattice | GC112, GC118-119, GC127, GC134 | Strong on labelled lattice |
| Ghost-free spin-2 below the regulator threshold (spinor + PV partners) | GC118, GC124-126 | Accepted by PI 2026-12-08 |
| Tensor waves at light speed carrying the static G | GC132, GC135 | Supported (labelled, Euclidean continued) |
| Equivalence principle for knots (active = passive = inertial, ~h^2) | GC95-96, GC123 | Strong (couplings assumed) |
| Construction converges to the continuum when fields are resolved; earlier wrong-sign responses were coarse fields + odd-in-mass artefacts | GC152-158 | Strong |
| Paired (+m/-m) regulators are required in Wilson-spinor response tests | GC152-153, GC163B | Strong |

## Ruled out or abandoned (and why)
- Model G as written: stationary particles have zero net G, so no long-range gravity (EX002-EX007).
- Absorption/drag as inertia; net-absorption gravity defines a rest frame (GC17-25).
- Scalar (Nordstrom) gravity: no light bending (GC26). Rule catalogue CRR: no order-free persistent particle rule (GC36).
- CDT as the route to local rates: fixed-time ensemble does not impose the constraint; stopped by PI 2026-12-08 (GC122).
- Hodge (Dirac-Kahler) fermions as the vacuum: negative-norm spin-2 (GC114-115); spinors replace them.
- Torsion as a mass mechanism: feedback 1/8 of what is needed, no light mode; paused, not proven impossible (GC160, P26).
- Everpresent Lambda in 4D: amplitude ~100x too large; 4D run aborted (GC144-146).

## Open questions, in priority order
1. **Origin of mass.** Can one set of microscopic rules give a localized massive excitation, its inertia and its
   gravitational response? P20 and P25 give criteria only with an added attraction; no spontaneous gap in the signed
   CVM vacuum (GC159 P19-P21, P25, GC160).
2. **Sourcing and dynamics.** Why must geometry respond to matter? Test whether the same constraints support the
   exterior response and remove the growing constraint modes (GC132, GC135, GC127, P17). GC179: the uniform part of
   P17/P18's obstruction is GR's own no-static-flat-box rule (within a homogeneous ansatz, assuming real-time continuation,
   the CVM's homogeneous sector gives Friedmann). P17's anisotropic mean force remains.
3. **The microscopic rule for geometry.** What fixes the point process and connectivity, rather than assuming
   Poisson-Delaunay? (GC161-162 screens; GC128 number = volume.)
4. **Entropy.** Return to fixed-volume stationarity only with an independent microscopic rule (GC120, GC159).

## Active and pending
- GC163A-E PI CLOSED 2026-12-21 23:51 UTC; GC163F deferred (see below).
- **Pause (2026-12-21):** no new physics runs until this reorganization is merged and Codex has audited the catalog.
- GC159 analytical programme (Codex): PI closure open.
- **EX-GC164** (2026-12-22, PI CLOSED): on a supplied internal ring, the paired signed vacuum picks the twist that
  gives fermions a mass (~pi t/n), with no added attraction; universal fall needs ring hops weighted by one tick. Ring size
  and hop are inputs. A candidate route for open question 1 (origin of mass).
- **EX-GC165** (2026-12-22, PI CLOSED): fermions trapped where that twist is reversed form a self-held bag
  (8 fermions, 3.8% binding, 16-site ring only); fragile (stiffness sign fails on small rings, gradient expansion poor).
- **EX-GC166** (2026-12-22, PI CLOSED): the EX-GC165 bag survives exact (determinant) walls and regulators heavier than the ring modes on the 16-site ring (8 fermions bind 3.8%); on 4- and 8-site rings heavy regulators flip the vacuum to the massless twist, so the mass mechanism needs rings long compared with the regulator length. Next if wanted: wider walls, inertia and gravity of the bag.
- **EX-GC167** (2026-12-22, PI CLOSED): computed fully in spherical geometry with a free profile, the 16-site bag stays
  bound by 1.8% +- 0.3% (not 3.8%); a smooth lump, stable to shape and size changes; the 24-site ring has no bag.
- **EX-GC168** (2026-12-22, PI CLOSED): 8 fermions bind 20% / 7.1% / 1.8% on 12- / 14- / 16-site rings, none at 18-24;
  the band (~12-16) sits just above the regulator vacuum flip. Ring length acts as a chosen coupling, not a prediction.
- **EX-GC169** (2026-12-22, PI CLOSED): the bag's vacuum-made mass, binding included, weighs its energy under the
  counting rules to ~0.3% (von Laue). But the bag disappears when the regulator masses are scaled by 0.8 or 1.25 (only
  ring 8 at 0.18% survives): a tuned window next to a vacuum instability.
- **EX-GC170** (2026-12-22): replace the ring/twist model's regulators with a coupling in the vacuum's geometry
  (circulation + deformation). D0 PI CLOSED 2026-12-22: without regulators the twist is still picked and stable,
  but 20-28x stiffer, and no bag forms on rings 4-20 (the 165-169 bag came from the regulators). Desk checks (PI CLOSED):
  half-turn twist from rotation needs true spinors; shape cycles of winding 2 give it topologically; deformation modes
  cannot replace the regulators (STr 1 = -11). Options 2/4 (PI CLOSED): hinge rings give spread lattice-scale
  masses; no balance point for ring size. Surviving route: spinor following a winding-2 shape cycle per tick. [Plan](spec/EX-GC170_plan.md).
- **EX-GC171** (2026-12-22, Stages A and A2, PI CLOSED): a true spinor riding its cell's winding-2 shape cycle.
  Registered dispersion and winding tests failed (frame turned the wrong way in the frozen operator); post hoc the
  consistent rule is exactly the GC164 pi ring (isotropic) and the vacuum prefers winding 2, weakly over 0. A2
  re-run registered this: margin over winding 0 1.8e-7 per site at n 12 (~n^-5.4); winding 1 costs ~3000x more. [Plan](spec/EX-GC171_plan.md).
- **EX-GC172** (2026-12-22, Stage A, PI CLOSED): untwisted boson ring as the fermion ring's regulator
  (Scherk-Schwarz). Vacuum terms cancel with no tuning, but G has the wrong sign (lattice = supertrace rule to 2-4%).
  Ring-regulator route closed unless something else makes bosons heavier. [Note](results/EX-GC172/EX-GC172_note.md).
- **EX-GC173** (2026-12-23, PI CLOSED): an infinitely wide side box by integration over side momenta (~3,000 points)
  works in the continuum, which then shows the Einstein sign at long waves (R +0.33/+0.75 at ripple 16/32). The
  lattice (spacing 1/8) runs 7-32% above the continuum at small side momenta. PI: line not pursued. [Note](results/EX-GC173/EX-GC173_note.md).
- **EX-GC174** (2026-12-23, Codex owner, PI closure pending): scalar length-pair Hessian and hardening quartic; positive smooth scalar/spinor reference, single-mode count insufficient (~75% flat residual). [Note](results/EX-GC174/EX-GC174_note.md), [Claude review](review/EX-GC174_claude_review.md), [response](review/EX-GC174_response.md).
- **EX-GC174B/C** (2026-12-23, desk complete, PI closure pending): B: five normalized child volumes give four local invariant modes, but shared-face transport has a one-mode sign flip at odd hinges (52.3% of GC170's flat sample by parity). [B](results/EX-GC174/EX-GC174B_note.md). C: combined external Wilson + internal strain reproduces GC171's full regular flat squared spectrum at equal twists and preserves h<n moments at opposite twists, conditional on common coefficients and transport. [C](results/EX-GC174/EX-GC174C_note.md). No combined physical multiplet or finite-grain gravity. Next: see GC174T for the conditional transport alternative.
- **EX-GC174T** (2026-12-23, desk complete, PI closure pending): shared-face holonomy S5 on two tiny flat complexes (zero exact invariant sum-zero modes); intrinsic facet-rank matching minimizes the GC174 convex mismatch and gives trivial holonomy/four modes. Conditional new rule; ties, shape stress and physical dynamics unresolved. [Note](results/EX-GC174/EX-GC174T_note.md). Next: see GC174U.
- **EX-GC174U** (2026-12-23, desk complete, PI closure pending): literal facet matching has a generic crossover cusp and metric-dependent background cost. Independent registry with positive bosonic harmonic link energy strictly prefers trivial loop transport (closed-walk proof, tiny checks), without extra matching stress relative to identity scalar transport. Conditional; full Wilson operator and signed fermion vacuum may change preference, registry dynamics not derived. [Note](results/EX-GC174/EX-GC174U_note.md). Next: see GC174V.
- **EX-GC174V** (2026-12-23, desk complete, PI closure pending): scalar S5 registry cannot act on existing true spinor as same independent four-component permutation. Registry-neutral spinor compatible with flat common strain and survives positive holonomy controls; sign-coupled spinor favors odd flux in signed vacuum. Noncommuting shifts add genuine spin terms. [Note](results/EX-GC174/EX-GC174V_note.md). Next: see GC174W.
- **EX-GC174W** (2026-12-23, desk complete, PI closure pending): prior vertex spinor vs simplex volume mode counts mismatched; literal shared-face coupling rank one; equal five-port interface requires new connectors. Conditional co-located full-Wilson irregular action favors neutral registry defects (complete-star link controls too), unlike positive graph reference. No physical dynamics/gap or bulk gravity inference. [Note](results/EX-GC174/EX-GC174W_note.md). Hold D/E/breather; reopen only with derived common support and contacts, conservative dynamics and physical full signed selection.
- **EX-GC174X** (2026-12-23, Claude, PI CLOSED): four spin-free scalars per Dirac field on the same vertices, no PV: uniform strain cancels exactly; tensor ripple Einstein sign, cutoff-scale (1/a^2); lattice fermion alone has the opposite sign; odd-in-mass part survives. [Note](results/EX-GC174X/EX-GC174X_note.md)
- **EX-GC174Y** (2026-12-23, Claude, PI CLOSED): ring keeps the Einstein sign; sign survives Wilson r 0.5-1.5 but size varies ~4x; one G fails (conformal/tensor -2.7 vs EH -12, worse on refinement) -> lattice non-covariance, needs a more covariant cutoff. [Note](results/EX-GC174Y/EX-GC174Y_note.md)
- **EX-GC175** (2026-12-23, Claude, PI CLOSED 2026-12-24): from the [vacuum-ordering discussion](discussions/2026-12-23_fermion_derived_bosons_and_spontaneous_vacuum_ordering.md) ([review](review/discussion_2026-12-23_vacuum_ordering_claude_review.md)). Condensate (NJL sigma/pi) bosons cancel only -1% to +17% of the fermion's uniform-shear term (~1% when mass << cutoff); GC174X's cancellation needs independent bosons. The condensate route stays open for mass only; its gate is a geometry-supplied coupling above the gap threshold (P20/P26). Catalog tag: vacuum ordering / condensate. [Note](results/EX-GC175/EX-GC175_note.md)
- **EX-GC176** (2026-12-24, Claude, PI CLOSED): event-displacement (spring) bosons with fixed rest lengths cancel the fermion's uniform-shear term at a tuned stiffness ratio (k2/k1 ~ 2; 95-102%); twist-charged ring bosons always give G <= 0 (closed). Tested in GC177: on the random substrate it fails. [Note](results/EX-GC176/EX-GC176_note.md)
- **EX-GC177** (2026-12-24, Claude, PI CLOSED): on the random substrate, springs that remember a reference shape add an extensive shear (graviton-mass) term; intrinsic springs (relaxed, rebuilt) give none, like the fermion. GC176's match was artefact vs artefact; displacement bosons closed for the uniform term. [Note](results/EX-GC177/EX-GC177_note.md)
- **EX-GC178** (2026-12-24, Claude, PI closure pending): the +-m regulator pairing is a twisted-mass fermion doublet up to a small m^2 lattice term (curved response agrees 1-5%); the pairing reads as a flavour partner, with a positive determinant. PV fields remain. [Note](results/EX-GC178/EX-GC178_note.md)
- **EX-GC179** (2026-12-24, Claude, desk, PI CLOSED): the CVM's uniform sector is GR's: at zero spatial momentum the clock has almost no stiffness and the scale-factor term is -5.94 vs EH -6 (half spacing), same G; GC129's NI family is the same mode nonlinearly (growth 1.0452 vs 1.0454). With number = volume, within a homogeneous ansatz and assuming real-time continuation, this gives Friedmann with Newton's G and Lambda as an integration constant, so the uniform part of P17/P18's missing mean force is the expansion GR requires (no flat dust box stays static; Codex review corrected a turning-point remark). Planned Stage B dropped (duplicate of GC129 N4). [Note](results/EX-GC179/EX-GC179_note.md)
- **EX-GC180** (PI CLOSED 2026-12-24 16:09 UTC; Claude + Codex comments, design note, no runs): why geometry sits at the stationary point. Relaxation ruled out (the point is a saddle); working candidate = sum over event histories with the matter determinant as the only weight, written as a local reversible rule, no fixed foliation. T1 done (desk): Planck length 0.58/mu (the vacuum's mass scale), tensor fluctuations 0.8 l_P/R, geometry loops ~3.5%, so the stationary geometry dominates wherever the Einstein action is local. T2 answered from records: a Euclidean sum cannot favour flat geometry (conformal-factor problem). Real-time design: a spatial Hamiltonian rule gives positive geometric inertia (wrong sign for GR), so the rule must build spacetime events. Next: R0 (desk sign check), then R1 (CDT with summed time extent). [Design](spec/EX-GC180_design.md), [T1](results/EX-GC180/EX-GC180_T1_note.md), [T2](results/EX-GC180/EX-GC180_T2_note.md), [real time](spec/EX-GC180_realtime_design.md) R0 (desk): the forecast positive scale-factor inertia FAILED: the PV-weighted counted sea gives GR's negative -(3/8piG) adot^2 with the tensor G (1.03-1.12x), so Born-Oppenheimer spatial rules (R4) are not excluded by sign; open: what microscopic counting gives the PV minus sign. R0b (desk): with the lapse as tick rate (H = N h(a)) the counted sea's slow response gives the full GR minisuperspace in real time (no lapse kinetic term, -(3/8piG) a adot^2/N, Lambda-like vacuum energy), so Friedmann follows without continuation; open: microscopic PV sign, inhomogeneous real-time modes. Codex review: the negative sign needs PV weights (positive-norm slow-coordinate rules give positive inertia); R0c: one physical flavour on the 4D lattice has the wrong conformal sign and is non-covariant, Einstein structure appears only once STr m0 = STr m2 = 0. Next (desk): reconcile physical bosons' negative Euclidean weight with their positive adiabatic inertia; no R1 yet. R0d: creating elements does not help (positive energy cost by the variational principle); Codex's and Claude's boson ideas withdrawn; the surviving route is the constraint as a counting/entropy balance (Jacobson/Padmanabhan type).
- **EX-GC181** (2026-12-24, desk, PI CLOSED 17:02 UTC): physical vacuum entanglement per area (one scalar, no PV) is isotropic (1.9%) and self-averaging on the random Delaunay substrate, 30% anisotropic on the cubic grid; the entropy route has a positive, direction-free G from physical fields. Next: does matter on that substrate gravitate with G = 1/(4 eta)?
- **EX-GC182** (2026-12-24, desk, PI CLOSED 17:59 UTC): same field on the random substrate gravitates attractively and isotropically, but eta*4G = 1.94 (Jacobson identity fails by ~2; grid 0.34-0.44 and anisotropic). Open: is the factor universal (other masses, rebuilt mesh)?
- **EX-GC183** (2026-12-24, desk, PI CLOSED 19:20 UTC): FEM factor mass-independent (1.93 vs 1.94); a mesh-free substrate kills the uniform term but gives eta*4G 4.6-7.2 (mass-dependent): the ratio is rule-dependent, Jacobson identity holds on none. Open: a coupling rule with eta*4G = 1 (selection rule).
- **EX-GC184** (2026-12-24, desk, PI CLOSED 22:43 UTC): volume-preserving control (Codex 183 review): fixed mesh has a genuine graviton mass (0.27/vol, half its old uniform term); mesh-free one is ~0 but weakly bounded. Slab entropy: FEM eta*4G 2.06 / 2.26 (m 0.5 / 1), ~10% mass dependence; Jacobson ratio 1 on no substrate. Open: a principle that fixes the coupling (test, not tune).
- **EX-GC185** (2026-12-24, desk, PI CLOSED 22:43 UTC): Kleinert-Zaanen world nematic = connections follow the current metric; gives Einstein on tensor modes but wrong-sign scalar (GC180 obstruction stays). Untested: tensor stiffness on a Delaunay-in-metric rebuilt mesh (needs a 3D flip engine).
- **EX-GC186** (2026-12-25, desk): counting (number = volume) neither holds a quantum network together nor fixes the scalar sign; the one known cohesion mechanism (causal sets) is Lorentzian interference of an inserted EH action. Open: does a matter vacuum on a causal set induce it?
- **EX-GC187** (2026-12-25, screen): first causal sets in the repo. One scalar vacuum separates layered from geometric orders by ~0.001 N^2 against their entropy 0.17 N^2 (BD action 0.5 N^2), and its log-det favours layered orders: matter does not induce causal-set cohesion at one loop.
- **EX-GC188** (2026-12-25, screen): phase-geometry exchange rules (Codex's plus three probes). None sees a mass at rest and uniform matter while ignoring a vacuum-energy shift; a volume-preserving flip is blind to uniform matter by symmetry; with dark ring modes removed (post hoc) the patch heats to a geometry lottery. Points to a volume-changing move whose rate is set by the tick count, i.e. a constraint, not a flip rate.
- **EX-GC189** (2026-12-25, desk): GC122's 0.25-0.4-of-GR deficit is G-independent (entropic), so not partial gravity. Fixed-volume CDT gets the conformal sign by counting but no sourcing; the counted vacuum gets sourcing but not the sign; both lack a summed local lapse = locally causal DT (designed 12-06, never built). [Corrected 2026-12-25: that sign is right only for the empty universe; relative to matter it is the wrong one, see EX-GC191 plan.]
- **EX-GC190** (2026-12-25, desk): summing a local lapse (tent moves) imposes a constraint whose content is the weight. CVM's Poisson counting is volume-only, so it adds nothing (constraint falls on the matter effective action); counting gluings between slices gives a scale kinetic term (-d^2/2n). Open: its sign relative to matter (minisuperspace transfer-matrix test).
- **EX-GC191** (2026-12-25): counting gluings gives matter the wrong sign (R +1, GR negative). Plus/minus signs can reach GR's sign only where another mode dominates the sum (0 of 2508 patterns otherwise). A phase on size changes that turns the same way as matter's phase works and converges. Open: does the vacuum supply such a phase? The locally causal engine loses its main motivation.
- **EX-GC192** (2026-12-25, desk): with smooth time the vacuum's size-change phase turns the wrong way for every species. With time in ticks, a split-step walk gives GR's sign pattern (scale negative, diagonal shears positive) for light fermions in a window of tick lengths; my forecast said it would not. The ratio is not fixed at −3, and the vacuum may decay through interactions (untested; the next cheap test).
- **EX-GC193** (2026-12-25): the EX-GC192 lead fails its kill test. Wherever the ticking vacuum has GR's sign pattern, a weak interaction makes it decay (2.3-6.6 g² events per cell per tick), and in one connected band the good sign and the decay have the same cause. Next question: does requiring that neighbouring cells may tick in any order force GR's constraint and its sign (re-read EX-GC34I/J/Z first)?
- **EX-GC194** (2026-12-25, desk): "cells may tick in any order" forces GR's constraint, the scale/shear ratio −3 and one light cone, but not the sign of G. With the rule in place, matter attracts exactly when gravitational waves have positive energy, so one sign is left to explain. Next question: on a random substrate, does one ordinary field (no PV partners) give the scale-type ripple in GR's ratio to the shear ripple of EX-GC182? [Corrected 2026-12-25: that ripple test is withdrawn; its static target would be −1, not −3, and the "one sign left" statement assumes the rule holds. See the addendum.]
- **EX-GC195** (2026-12-25, design note): a history whose weight depends only on its events and links is order-free by definition, but smooth histories must still win, and our networks have no before and after yet. Gates A to D say what would prove it wrong. First: does one ordinary scalar on a 1+1 random network give the known negative scale term, −1/(24π)?
- **EX-GC196** (2026-12-25): gate A passes. One ordinary scalar on a 1+1 random network gives the known negative scale term (0.949 ± 0.033 of −1/(24π)) when the network is rebuilt for each geometry, and a positive one when it is not. Known result, imaginary time, no gravity in 1+1. Next is gate B: does the same network describe real time?
- **EX-GC197** (2026-12-25): gate B. Registered gate not passed (two of five forecasts used infinite-space formulas for a periodic box); not killed, and a held-out check with box formulas passed. For one free field the averaged network meets the real-time condition beyond about two cells. Particles have positive inertia; the negative scale term comes from the rule that adds cells. Next (paper): does any-order ticking fix that extra term?
- **EX-GC198** (2026-12-26, desk): any-order ticking forces the extra negative scale term in 1+1, with sign and size. In 3+1 it only cancels the particles' positive inertia; 1/G and its sign stay free, so they must come from the rule that makes and connects cells. One forecast failed (two free constants in 3+1, one after tilted slices are included). Next idea: a smallest real-time 1+1 rule that adds cells, checked for tick order.
- **EX-GC199** (2026-12-26): the smallest real-time 1+1 rule that adds cells. Matter follows bent time slices if new cells are blended in over about two cells; dropping a cell in fails. The vacuum phase left over is positive, about 1/(24π), so the forced negative term must be written into the rule by hand. Three of five forecasts failed, one from a sign error; corrected versions passed held-out checks. Next idea: add layers along two directions in 3+1 and read off the cross term, which is where 1/G sits.
- **EX-GC200** (2026-12-26): layers of cells along two directions in 3+1. Candidate rule: the extra phase depends only on how many cells are made. It then leaves Einstein's form for axis stretches, with the −3 and G > 0 for any ordinary matter. Phase and strength are still put in by hand. Untested: slanted shears and gravity's wave speed (EX-GC105/106 warn). Next: desk check of existing records for a cell structure where gravity and light share one speed for one ordinary field.
- **EX-GC201** (2026-12-26, desk): only points random in time as well as space, on a rebuilt network, allow one speed for gravity and light with one ordinary field. Old records scored one field at a time (never done before) show attraction there: one positive Newton constant fits both ripple types in 2+1, and the 4D shear ripple has the right sign and k² growth. Limits: imaginary time, one Wilson strength, size of G unexplained, no 4D size-type ripple. Next: that 4D size-type ripple (Einstein fixes its ratio at −12), at two Wilson strengths. **Corrected by EX-GC202: the attraction claim is withdrawn; the point about random spacetime networks stands.**
- **EX-GC202** (2026-12-26): corrects EX-GC201. The determinant scored there contained the product of cell volumes, which supplies all of the attraction. One fermion field by itself weakly repels on the random 4D network, at two lattice forms, and in 2+1. Whether shear and size share one G stayed unresolved. Lead: a "roomy cells count more" weight gives Einstein-type attraction from geometry alone, but its strength is free. Next: one ordinary scalar on the same network, correctly scaled.
- **EX-GC203** (2026-12-26): one ordinary scalar field, correctly scaled, attracts on the 4D random network; the fermion repels, so the net sign depends on the mix of fields (at least four real scalars per Dirac fermion). The same-G test was narrowly failed and is noise-limited (size/shear 1.95 ± 0.40); the cell volumes alone pass it (1.03 ± 0.06). Next: 16 more networks for the size ripple only.
- **EX-GC204** (2026-12-26, desk): Gauss's law does not fix a photon-like field's geometric weight by counting states. No cell volume survives the counting, and the leftover constants depend on the electric charge, because curvature lowers the number of links (N4 = 31.8 N0 − 2.31 ∫R). So any constant per link is a Newton term. A no-jump rule (a new link of zero size changes nothing) forbids such free constants. Next idea: fix the power of the cell volume by asking that adding an idle point change nothing on average. The 16-network step after EX-GC203 is withdrawn (it could fail the test but hardly pass it).

## Deferred (with the reason, so it is not re-proposed by accident)
| Item | Deferred | Why | What would reopen it |
|---|---|---|---|
| GC163F, 4D paired-regulator Poisson spinor shear at boxes 8/12 | 2026-12-21 | Duplicates GC137's main question; only a refinement | A result contradicting GC137, or a paper that needs the tighter bound |
| GC137 Stage B2, 4D curved one-G | 2026-12-11 | Not affordable or meaningful at L4-6 | A cheaper 4D curved engine |
| Einstein-sign test in wide 4D boxes (~130 cells) | not attempted (GC158, 2026-12-19) | Beyond the current solver | A new solver |
| Wide-box lattice Einstein test of construction B (spacing check of the GC173 small-momentum excess, then a difference-only lattice integral) | 2026-12-23 | PI: not worthwhile now; back to vacuum microstructure | A reason to need construction B's own Einstein coefficient (e.g. a paper claim) |
| GC29B | 2026-11-22 | PI: "we will defer 29B" (archived handoff); the common-metric question moved to GC30 | A reason to revisit GC29A |

## Where things are
- `RESEARCH_CATALOG.csv`: one row per study record (generated, `python tools/build_catalog.py`).
- `CVM_research_status.md`: findings by question, with evidence classes (Codex maintains).
- `GATES.md`: confirmatory registrations. `explore/LOG.md`: pre-run entries for explorations (from 2026-12-22).
- `results/`, `spec/`, `src/`, `review/`: study records, plans, code, reviews. `paper/`: current exploration history.
- `archive/`: the old handoff, exploratory log through GC163, stage log and superseded drafts. Read-only.

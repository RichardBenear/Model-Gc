# EX-GC137 Stage B plan: curved metrics on the 4D random spinor substrate (EXPLORATORY)

CVM, our construction. PI 2026-12-11 16:33 UTC: "let's go to the next stage". **Not run.** Needs a cap. Stage A
closure not yet given (it is not inferred from this request).

## Goal of Stage B
Measure how the random-substrate spinor vacuum responds to a **non-uniform** (curved) metric, so that the induced
stiffness of gravity can be read off. Two channels:
- TT: h_xy = eps cos(k z) (a transverse-traceless wave; for EH this has a positive k^2 stiffness K_T);
- scalar: conformal factor g = (1 + 2 eps cos(k z)) delta (EH gives the opposite-sign, -6x-type stiffness).
"One G" = both channels come out of one Newton constant in the EH ratio, with no k-independent (graviton-mass) piece
beyond the covariant cosmological term (which must follow sqrt(g)). Stage A already showed the k = 0 limit (uniform
strain) has no extensive term on random points.

## Two problems Stage A exposed, which decide the order of work
1. **Noise.** Re-linking noise per sample grew ~L^3 (sd 0.08/0.15/0.29 at L4/5/6, eps 0.3). A rough size of the
   curved signal at L6, k = 2 pi/6, eps 0.3 with the Stage A PV set is ~0.03 per sample, i.e. 10x below the noise:
   ~1000 samples per point as things stand (~40 core-h each). Not affordable without a noise cut.
2. **Box size.** Sparse-LU log-dets stop at L6 (L7 is 65 s per log-det). At L6 the longest wave has k a ~ 1, not
   the k^2 regime, so the result has to be compared with the **continuum one-loop form factor at the same k on the
   same torus** (computable as an exact finite momentum sum), not with a k^2 coefficient.

## Stage B1 (proposed now): curved engine + noise cut + the decisive construction gate
1. **Curved construction (intrinsic to the order that matters).** Points Poisson with density sqrt(g). For each
   vertex i, take its neighbourhood, map it with the symmetric vierbein of g at x_i (so the metric is flat there), and
   take the Delaunay/Voronoi star of i. Edge weights |*e_ij| and lengths are the average of the i-side and j-side
   values, i.e. the metric at the edge midpoint up to O(eps (ka)^2): the first-order (eps k a) error cancels by
   symmetry. Vertex volumes from the pyramid formula. Frames = symmetric vierbein at each vertex; spin transport
   U_ij = Spin(4) lift of the Levi-Civita connection integrated along the edge (midpoint rule, analytic for these
   one-coordinate metrics). For constant g it reduces exactly to Stage A (gate).
2. **Pure-gauge gate (the key test of the construction).** Metric = pull-back of flat space by a long-wave
   diffeomorphism x -> x + xi, xi_x = (eps/k) sin(k z). An exactly intrinsic substrate gives zero mean response; any
   leftover measures the construction error. It must be small compared with the TT signal before B2 is worth running.
3. **Noise cut (development, dev seeds).** Try, on the uniform strain at L5 where the target is known:
   (a) 4-flavour PV sets with STr M^0 = M^2 = M^4 = 0 at heavier masses (GC133D-style: the pilot already showed 2x
   less noise for one such set); (b) larger eps with antithetic +/- pairs; (c) a control variate (the same points with
   frozen links, whose response is smooth). Pick by a rule fixed in advance: the largest reduction of
   sd/signal for the curved TT signal estimate, with the induced stiffness STr M^2 ln M^2 kept >= 0.2.
4. **Continuum target code.** The one-loop TT and conformal response of free massive Dirac fields (PV set) on the
   same antiperiodic 4-torus at the same k, as a finite momentum sum, checked against the known flat-space k^2
   coefficient (induced 1/16 pi G = STr M^2 ln M^2 / (96 pi^2) up to the standard factor, to be pinned in the desk
   step) at large L.

B1 deliverable: a frozen B2 plan with costed sample counts, or a stop if the gauge leftover or the noise makes B2
unaffordable. B1 runs only development-scale jobs (L4-6, tens of samples).

## Stage B2 (later, own go-ahead): the measurement
TT and conformal responses at L5 and L6 (k = 2 pi/L, maybe 4 pi/L), random substrate vs continuum target vs
labelled grid; forecasts: random matches the continuum form factor in both channels (one G), grid carries a
k-independent graviton-mass term. Cost set in B1 (expected 10-40 core-h, PC if long).

## Cap requested for B1
3 core-h (cloud), in-run stop 2.8. Development and the gauge-gate samples are counted.

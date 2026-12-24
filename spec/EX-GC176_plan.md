# EX-GC176 plan: can the substrate supply the bosons that cancel the fermion vacuum term?

2026-12-24 · EXPLORATORY desk screen · Claude · CVM, our construction. **Plan only: nothing has been run.**
Running needs Richard's go-ahead and a cap (suggested 0.4 cloud core-h, own stop 0.35).
Source: ideas 1 and 3 in the thread after [EX-GC175](../results/EX-GC175/EX-GC175_note.md) ("yes, write the plan",
Richard, 2026-12-24 00:12 UTC).

## The question
GC174X showed that four real scalars per Dirac field, carrying the fermion's spin-free operator P_B, cancel the
uniform-strain (graviton-mass) vacuum term exactly. GC175 showed that the fermions' own condensate modes cannot play
that role (they cancel 1-17%). This screen tests two candidates that the substrate might supply instead:

- **Part A, event-wobble bosons (idea 1).** In 4D each event has four coordinates. Its small displacements are four
  real scalars on the same vertex as the spinor, the count and support GC174X needs (GC174W's simplex modes failed on
  support). Do these displacement modes, with a natural spring cost, cancel the fermion's uniform-shear term?
- **Part B, ring bosons with a different twist charge (idea 3).** GC172's untwisted boson ring cancelled all
  lattice-scale terms but gave G < 0, because a massless boson mode stayed. Can a boson ring that sees the vacuum
  twist with charge q (boundary phase q*pi, fermions have q = 1) give G > 0?

## Prior-work check
```
Prior-work check
- Question: can event displacements (A) or a twist-charged boson ring (B) supply GC174X's cancelling bosons and
  keep an attractive G?
- Searches run: build_catalog --search phonon; vertex position; jitter; spring; displacement; elastic; Scherk;
  twist; STr; Finkelstein; translation. grep -ril "phonon|vertex displacement|point displacement" results spec docs archive.
- Closest earlier studies:
  GC174X (PI CLOSED): 4 spin-free scalars on the spinor's vertices cancel uniform strain exactly; Einstein-sign ripple.
  GC175 (PI CLOSED): condensate sigma/pi cancel only -1% to +17%.
  GC172 (PI CLOSED): untwisted boson ring cancels STr m^2p (p < n) but K_N = 0.0179 STr m^2 ln m^2 < 0 (G < 0).
  GC170 T5 (PI CLOSED): cell deformation modes give STr 1 = -11, so they cannot replace the regulators.
  GC174B/W (Codex): four simplex-volume modes per cell; support mismatch with the vertex spinor.
  GC159-P24 (Codex, open): moving the cells is close to a coordinate change at long wavelength, not at lattice scale.
  GC174U (Codex): bosonic link energy prefers trivial transport (light bosons).
- What is new: (A) event displacements as the boson sector, never tested (no phonon/displacement row in the catalog);
  (B) boson twist charge q other than 0 or 1.
- Could existing data answer it? (A) no. (B) partly: GC172's supertrace rule gives B from mass sums alone.
- Would the result change our direction? yes: a near-cancelling displacement sector would derive the GC174X bosons
  from the substrate itself; a clear failure closes both ideas cheaply.
- Class: discovery (A), extension (B).
- Recommendation: run, desk scale.
```

## Part A: event-wobble bosons (regular 4D lattice, momentum space)
- **Fermion:** flat Wilson-Dirac, r = 1, mass m, hypercubic L^4, antiperiodic. Uniform volume-preserving shear stretches
  the lattice spacings a = (e^eps, e^-eps, 1, 1): hop sin p_mu / a_mu, Wilson term r(1 - cos p_mu)/a_mu. Spin-free
  square P_B = sum_mu sin^2 p_mu / a_mu^2 + (m + r sum_mu (1 - cos p_mu)/a_mu)^2. Vacuum F_F = -2 <ln P_B>, the same
  convention as GC174X (one Dirac field = -(4/2) ln of the spin-free square).
- **Displacements:** u_x in R^4 at every vertex. Central springs on nearest-neighbour bonds (stiffness k1) and on
  face-diagonal bonds (k2, needed for shear stability). Bond Hessian
  H_b = k [ l^ l^T + (1 - l0/|l|)(I - l^ l^T) ], dynamical matrix D(p) = sum_b H_b (2 - 2 cos p.n_b).
  Two rest-length rules:
  - **A-fixed:** rest lengths l0 are those of the unstrained lattice, so shear pre-stresses the springs;
  - **A-relaxed:** rest lengths follow the current geometry (l0 = |l|), so only bond directions change.
  F_ph = (1/2) <ln det D(p)> over p != 0 (periodic grid; the four translation zero modes dropped). Overall k drops out
  of the shear coefficient, so only k2/k1 matters: k2/k1 = 0.5, 1, 2.
- **Score quantity:** c = d^2F/d eps^2 at 0 (Richardson, eps = 0.01, 0.02, as GC175). R_A = c_ph / (-c_F). Exact
  GC174X-type cancellation would be R_A = 1 at every m.
- Settings: L = 12 and 16; m = 0.3 and 0.6; 2 rules x 3 stiffness ratios.
- **Control A0:** four free scalars with P_B give R = 1 exactly (as GC175 F0).

**Forecasts (frozen):**
- FA1: no variant reaches GC174X's cancellation: |R_A - 1| > 0.3 for every rule, stiffness ratio and mass.
  Reason: P_B (x) I needs four degenerate, massive, polarisation-blind modes. Spring modes split into longitudinal and
  transverse branches with different speeds, carry no mass (they are Goldstone modes of translation), and have no
  Wilson-like term.
- FA2: R_A depends on m by more than 20% between m = 0.3 and 0.6 for every variant (the fermion term depends on m,
  the spring term does not).
- FA3: R_A depends on k2/k1 by more than 20% across 0.5 to 2 for at least one rule (no structural identity).
- Gate for a follow-up (not part of this cap): if any variant gives |R_A - 1| < 0.3, propose a random-substrate
  test on the construction-B Delaunay points (exgc147.Geo) with the displacement Hessian of the same spring rule.

**Reading set out in advance:** in the continuum a displacement field is a coordinate change, so its long-wave
modes should be nearly gauge (GC159-P24). If wobble bosons matter, it is through lattice-scale modes, the same
momenta that carry the fermion's shape term. That is why the test is worth running despite FA1.

## Part B: ring bosons with twist charge q (supertrace rule, then one lattice point)
- Ring tower as in GC172 (t = 0.5): fermion masses m_j = |sin((2j+1) pi / 2n)|; boson masses with charge q
  m_j(q) = |sin((2j+q) pi / 2n)|, j = 0..n-1. q = 0 is GC172; q = 1 is identical to the fermions.
- **B1 (desk, analytic):** STr m^2p = 0 for every p < n and every q (each power of sin^2 is a finite Fourier sum
  whose j-sum is q-independent). Check numerically for n = 4, 6, 8, 12, 16 and q on a grid of 0 to 2 in steps of 1/8.
- **B2 (desk):** K(q) = 0.0179 x STr m^2 ln m^2 (bosons q minus fermions), the GC172 rule (confirmed there to 2-4%).
- **B3 (lattice spot check):** q = 1/2 at n = 8 with the GC172 engine (`src/exgc172.py` respE, L = 24,
  a = 0.9; GC172 showed L 20-24 changes of 0.1-0.3%), fermion records reused from GC172; only the 8 new boson masses are computed.

**Forecasts (frozen):**
- FB1: STr m^2p = 0 to 1e-12 for p < n at every n and q.
- FB2: K(q) <= 0 for every q and n tested, with K = 0 only at odd integers q. Reason: the tower sum is a periodic
  function of the boundary phase, F(phi) = C + A1 cos phi + A2 cos 2 phi + ..., and K is proportional to
  F(q pi) - F(pi) = A1 (1 + cos q pi) + A2 (cos 2 q pi - 1) + ...; GC172 fixes A1 < 0, and for an m^2 ln m^2 cusp the
  higher harmonics fall as 1/l^3 with the same sign, too small to flip the sign.
- FB3: K(q) / K(0) is within 15% of (1 + cos q pi) / 2 for n >= 8.
- FB4: the lattice K at q = 1/2, n = 8 agrees with 0.0179 STr m^2 ln m^2 to within 0.8-1.2 (GC172's F2 band).
- If FB2 holds, idea 3 is closed on paper: no twist charge makes the ring bosons heavier on balance.

## Recomputation paths
- A: dense real-space Hessians on L = 4 (springs and P_B built from explicit neighbour lists, no momentum formulas)
  against the momentum-space values, to 1e-10.
- B: direct mass sums against the Fourier-harmonic form, and the B3 lattice point against the rule.

## Cost
A and B1/B2: seconds (4x4 matrices on 65,536 momenta; mass sums). B3: 8 masses on one grid with the GC172 engine,
about 0.03 core-h each by GC172's ledger (0.84 core-h for 27 jobs), so about 0.25 core-h. Cap 0.4 cloud core-h,
own stop 0.35 (B3 is dropped first if time runs short, and that is recorded).

## Not claimed
Regular lattice in Part A, not construction B. Springs are one choice of displacement cost; others (Delaunay volume,
Regge action) are possible, and Regge's flat-space vertex modes are exact zero modes, which is why springs are used.
No particle, no source, no dynamics. Only Richard closes this study and approves compute.

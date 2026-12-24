# EX-GC178 plan: is the +-m regulator pairing a twisted-mass fermion doublet?

2026-12-24 · EXPLORATORY desk check · Claude · CVM, our construction. Written and committed before any computation.
PI go-ahead: "go ahead with the desk check of the =/-m pairing" (Richard, 2026-12-24 03:40 UTC). Cap: exploratory
default 2 core-h; own stop 0.8 cloud core-h.

## Question
GC152-153 showed that Wilson spinors on construction B carry a lattice term odd in the mass, and that averaging each
field over +m and -m (same Wilson term) removes it. That pairing was a fix. Lattice QCD has a standard structure that
does the same job for a physical reason: a two-flavour **twisted-mass** doublet, D_W + i mu gamma5 tau3, whose
determinant det(D_W^dag D_W + mu^2) is even in mu in any background (given gamma5-hermiticity), positive, and at
maximal twist free of the leading Wilson artefacts. Is our pairing that doublet in disguise, and does the doublet give
the same curved-space response?

## Desk facts (set out before computing)
- Paired: det(D+m) det(D-m) = det(D^2 - m^2) (the two factors commute). Twisted: det(D^dag D + mu^2) with D^dag =
  gamma5 D gamma5. Both are even in the mass for every geometry, so both remove the odd term exactly.
- Flat free Wilson, per momentum: paired (s^2 + (W+m)^2)(s^2 + (W-m)^2) = (s^2 + W^2 + m^2)^2 - 4 W^2 m^2;
  twisted (s^2 + W^2 + mu^2)^2. They differ only by 4 W^2 m^2, a lattice term (W ~ a p^2 / 2), so both describe the
  same continuum doublet of mass m. The twisted form is the square of one operator; the paired one is not.
- This does not remove the Pauli-Villars regulator fields; it gives the +-m pairing (for physical fields and PV fields
  alike) the meaning of a flavour doublet.

## Prior-work check
```
Prior-work check
- Question: is +-m pairing equivalent to a twisted-mass doublet, and does the doublet change the curved response?
- Searches run: build_catalog --search twisted mass; doublet; Frezzotti; mirror; odd-in-mass.
- Closest earlier studies:
  GC152 (PI CLOSED): odd-in-mass Wilson term depends on cell shapes; it drove the earlier sign results.
  GC153 (PI CLOSED): +-m pairing removes it; even part anti-Einstein at s = 1/2, 1 (thin box).
  GC174X (PI CLOSED): dev box fermion even/odd parts (+214/+197 even, +28/+59 odd at m .3/.6).
  GC173 (PI CLOSED): thin boxes show the anti-Einstein sign in the continuum too.
- What is new: the twisted-mass doublet determinant on construction B; never tried (no catalog row).
- Could existing data answer it? partly (the algebra above); the curved comparison needs new numbers.
- Would the result change our direction? yes, modestly: a physical reading of the pairing, and possibly smaller
  lattice artefacts in the response.
- Class: discovery (small).
- Recommendation: run, desk scale.
```

## Steps
1. **Gate T0:** gamma5-hermiticity ||gamma5 D gamma5 - D^dag|| / ||D|| <= 1e-12 on one block of the GC174X dev box
   (construction B, L = 8, transverse 4) for the flat and a ripple metric. If it fails, stop: the twisted determinant
   is then not the doublet's.
2. **Flat lattice (momentum space, 4D, L = 16):** uniform volume-preserving shear coefficient (as GC175/176) of the
   paired doublet and the twisted doublet at m = 0.1, 0.3, 0.6.
3. **Curved (GC174X dev box, same builds and Bloch blocks as exgc174x_dev.py, eps 0.01):** ripple response
   D = 2 (Pi_cos2 - Pi_cos1) and uniform Pi_uni of (a) paired = (1/2)[ln|det(D+m)| + ln|det(D-m)|] and
   (b) twisted = (1/2) ln det(D^dag D + m^2), both per doublet component, at m = 0.3 and 0.6. Odd part of (b) is
   zero by construction; check (b) at -m equals +m to round-off.

## Forecasts (frozen)
- T0: passes (Wilson-type operators with Spin(4) transport are gamma5-hermitian).
- T1: twisted response at -m equals +m to 1e-10 relative (exact evenness).
- T2 (flat): the two shear coefficients agree at small mass and part as m^2: |diff| / |paired| at m = 0.6 is 2.5 to
  6 times that at m = 0.3, and below 10% at m = 0.1.
- T3 (curved): the twisted ripple D has the same sign as the paired even part at both masses, and differs from it by
  less than 40% at m = 0.3. (Uncertain: the box is coarse, so the 4 W^2 m^2 term is not small at m a = 0.3.)
- Reading set in advance: the dev box is thin (transverse 4), so its sign is not the physical Einstein sign (GC173);
  only the paired/twisted comparison is scored.

## Cost
Flat: seconds. Curved: per mass, 7 builds x 128 half-set blocks; the D^dag D factorisation costs more than D's. Time
one block first; drop m = 0.6 if the projected total exceeds the own stop, and record that.

## Not claimed
No physical doublet partner is identified in nature; this is a reading of the regulator rule. Only Richard closes
this study and approves compute.

# EX-GC170 desk checks T1, T3, T5 — rotation sign, deformation-cycle phase, mode balance (EXPLORATORY)

2026-12-22 · Claude · plan [spec/EX-GC170_plan.md](../../spec/EX-GC170_plan.md) section 4 · go-ahead Richard 21:21 UTC
("close D0 and then do the next checks") · desk algebra, seconds of CPU · status: done, **PI CLOSED 2026-12-22 (21:42 UTC, "close those checks")** · Our
construction. Code `src/exgc170_desk.py`, record `desk_T1_T3_T5.json`. No forecasts were frozen for these checks (the
plan called them desk algebra), so nothing below is scored.

## Result in one paragraph
**One option survives in a narrowed form and one fails.** (T1) A full turn gives the needed sign (-1, the half-turn
twist) only for a true spinor. The form field used in EX-GC164-170 (Whitney / Dirac-Kahler) is not one: a
geometric 2 pi rotation returns it to itself, which gives the *massless* twist. So option 1b needs either real spinor
fields (the GC118/GC136+ vacuum) or a rule that rotates only the spin index. (T3) Shape cycles of a cell do give
quantized phases, if the fermion follows the cell's principal axes. Once around the round (isotropic) shape gives
plus or minus a quarter turn, opposite for the two spin states. Twice around gives exactly the half-turn twist for
both. A cycle that avoids the round shape gives nothing. The mechanical version (Wilczek-Shapere net rotation at
zero angular momentum) is continuous and tiny: 0.61 eps^2 radians per cycle, so it cannot reach the half turn.
(T5) Deformation modes cannot replace the regulators. The 16 = 16 match counts field components (a vierbein has 4 x 4 =
16, a form field 2^4 = 16), but physical modes count 2 (graviton) + 3 (massive micro-rotation) = 5 bosons against 16
fermion modes. So STr 1 = -11 per cell and ring site, and the a^-4 vacuum term is not cancelled. Fluctuating the
metric itself is also the graviton's own loop, which double counts what induced gravity is meant to produce.

## T1 — sign of a full rotation
| object | action of the 2 pi rotation | sign | ring twist | lightest mass (n 12, t 0.5) |
|---|---|---|---|---|
| Dirac spinor | S psi | -1 | pi | 0.1305 |
| Whitney / Dirac-Kahler field (EX-GC164-170) | S psi S^-1, = Lambda(R) on the 16 forms | +1 | 0 | **0 (massless)** |
| same field, left (spin) index only | S psi | -1 | pi | 0.1305 |
Check: S g_mu S^-1 = R g to 1e-16; Lambda(R(pi)) has trace 0 (not trivial), Lambda(R(2 pi)) is the identity.
Reading: on a lattice, rotating only the left index is the "right-index connection" question of GC130/131, where the
two indices are not independent. For 1b the ring must carry real spinors, and a ring hop is then an on-site event. My
reading, not computed: an on-site event is counted like the mass term (weight N), which is what GC164 F5 needs.

## T3 — phases from deformation cycles (principal-frame rule)
| loop of the cell's strain | frame turn | ring phase, two spin states |
|---|---|---|
| planar shear, once around the round shape | pi | +pi/2, -pi/2 |
| planar shear, twice | 2 pi | **pi, pi (the half-turn twist)** |
| planar shear, three / four times | pi / 0 (4 pi) | +-pi/2 / 0 |
| 3D, once around a two-fold degenerate shape | pi | +-pi/2 |
| 3D, twice around | 2 pi | pi, pi |
| 3D, not around a degeneracy (once or twice) | 0 | 0 |
Mechanical (zero angular momentum) net rotation of an equal-mass triangle per cycle: 0.00151, 0.00606, 0.0244, 0.100 rad
at eps 0.05, 0.1, 0.2, 0.4, that is 0.61 eps^2, continuous.
Reading: the phases are topological. They are fixed by how many times the shape winds around a degenerate shape, not
by its size. The half-turn twist needs a winding of 2 (mod 4). A winding of 1 gives a spin-dependent quarter twist,
which the GC164 vacuum does not prefer: V(theta) is lowest at pi. Following the principal axes is a rule we would
postulate. It is not mechanics, and the mechanical phase is far too small. The ring-as-tick feature (weight N, so
universal fall holds) is unchanged. The winding is still an input unless a rule fixes it.

## T5 — signed mode counts (boson +, fermion -), per 4D cell and ring site
| content | components (off-shell) | physical modes |
|---|---:|---:|
| fermions: Whitney / DK field (4 Dirac) | -16 | -16 |
| metric | +10 | +2 (graviton) |
| micro-rotation (Cosserat, massive) | +6 | +3 |
| **STr 1** | **0** | **-11** |
The off-shell zero is the coincidence 4 x 4 = 2^4 (vierbein components vs forms). The vacuum-energy cancellation needs
physical modes, so 11 more bosonic modes per cell and ring site would be needed. GC161 adds that matching counts and
masses still leaves a signed curvature sum (4 Dirac: 4/3 from the spinor rows alone), so G would stay set by the lattice
spacing. **Option 5 as written fails at its first sum rule.**

## What this changes in the plan
- 1b (twist from rotation): **keep, narrowed** to true spinor fields. The EX-GC164-170 form field would come out
  massless under this rule.
- 3 (twist from deformation cycle): **keep, narrowed** to the topological (principal-frame, winding 2) version. The
  continuous Wilczek-Shapere version is dropped (about 0.6 eps^2, far too small).
- 1b and 3 merge naturally: a spinor that follows its cell's frame through a shape cycle of winding 2 per tick gets the
  half-turn twist, a tick-counted ring and a mass 2t sin(pi/2n), with no regulator and no selection energy. What it
  does not give: the values of n, t and the winding, and a localized particle (D0 removed the bag).
- 5 (mutual regulators): **drop as written**. The gravity-side regulator jobs stay open.
- Still untested: option 2 (hinge loops on random samples, about 0.2 core-h) and option 4 (radion balance).

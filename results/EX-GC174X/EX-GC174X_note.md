# EX-GC174X — Shared-strain bosons for the construction-B spinor, with no Pauli–Villars (results)

2026-12-23 · EXPLORATORY · Claude · CVM, our construction · PI CLOSED 2026-12-23 23:23 UTC ("close 174Y and X").
[Plan and pre-run spec](../../spec/EX-GC174X_plan.md) (pre-run spec aee3f009, addendum 1 398048e3 before any lattice record).
Engine `src/exgc174x.py`; driver `src/exgc174x_run.py`; continuum `src/exgc174x_cont.py`; gates `src/exgc174x_gates.py`;
scorer `src/exgc174x_score.py` → [scores.json](scores.json); recompute `src/exgc174x_recompute.py` → [recompute.json](recompute.json).

## Conclusion
If each Dirac field on the Delaunay points comes with four real scalars whose operator is the spin-free square of
the same Wilson-Dirac operator, then with **no Pauli–Villars fields**:
1. **Uniform strain cancels exactly** (the graviton-mass term that needed PV before is gone, 1e-10 relative). With an
   internal 4-site ring the only uniform-strain remainder is the twist term (−0.197 against ~2500 for a fermion alone).
2. **The ripple (k²) response has the Einstein (attractive) sign** in all 12 lattice cases (3 boxes × 4 masses), and in
   the continuum. It grows as 1/a² when the spacing is halved (ratio 4.06–4.14), so it is a cutoff-scale induced
   stiffness of the Sakharov kind: G is set by the lattice spacing, as it would be with a Planck-scale substrate.
3. But **the sign comes from the bosons outweighing the fermion.** On the lattice the fermion alone has the opposite
   (anti-Einstein) sign, and the four scalars are 1.55× larger with the Einstein sign. In the continuum both have the
   Einstein sign. So the result depends on the lattice boson being somewhat stronger than the lattice fermion, which is
   a lattice-scale (doubler) property, not a continuum theorem.
4. **The odd-in-mass Wilson artefact survives** (the scalars remove only ~15% of it), so the ±m pairing of GC152–153
   is still needed. With the pairing it cancels by construction.

## Scores (frozen, scored as written)
| Score | Forecast | Result | |
|---|---|---|---|
| S1 sign | Einstein sign, 12/12 | 12/12 negative (F64 −93.6, F128 −47.3, F256 −23.7 at m 0.3) | **pass** |
| S2 size vs fermion alone | ratio 1.5 to 6 | −0.54 to −0.55 (opposite sign to the fermion alone) | **fail** |
| S3 cutoff scaling F64/C32 | 2.5 to 6 | 4.06–4.14 | **pass** |
| S4 boson vs continuum (PV-weighted, F256) | within 15% and closer to ξ = 0 than BS | −0.00117 vs −0.00163 (28% off); BS = ξ = 0 in the continuum | **fail** |
| S5 spin-traced square cancels | ratio < 0.3 | 1.84–1.85 (it doubles instead) | **fail** |

Gates G1–G4 all pass (flat identity 1.8e-15; frame gauge 9.6e-16; cloud fermion vs GC158 PC record 1.8e-16; uniform
strain with ring 1.8e-7). Recompute from per-block values agrees with the scorer to 7.9e-7 and gives S1 pass, S2 fail.

Why the failures happened:
- S2: I assumed the lattice fermion behaves like the continuum fermion (the same sign as the scalars). It doesn't:
  the raw lattice fermion D is positive (+173 at F64) while the continuum fermion is negative (−20.6 at Lam 6).
- S4: the lattice scalar's finite (PV-weighted) part is 72% of the continuum one at F256 (70% at F128, 67% at F64,
  each against the continuum at its own ripple length). The signed finite part is 40% / 52% / 49% of the continuum. The thin transverse box
  (2) may matter (GC173 found 7–32% lattice excess at small transverse momentum for the fermion).
- S5: addendum 1 (before lattice data) already showed BS = ξ = 0 in the continuum for TT ripples. On the lattice BS is
  about 1.3× B0 instead, another lattice-scale difference.

## Numbers (paired even part, box totals; transverse physical 2, a = 1/8 unless C32)
| box | fermion alone | 4 scalars (−2 ln det P) | signed | PV-weighted signed (finite part) |
|---|---|---|---|---|
| C32 (ripple 8, a = 1/4) | +44.6 | −67.2 | −22.6 | +0.00134 |
| F64 (ripple 8) | +173.5 | −267.1 | −93.6 | −0.00113 |
| F128 (ripple 16) | +86.4 | −133.6 | −47.3 | −0.00089 |
| F256 (ripple 32) | +43.1 | −66.8 | −23.7 | −0.00044 |
(m 0.3; other masses within 1%.) Continuum PV-weighted signed: −0.00281 / −0.00171 / −0.00090 at ripple 8/16/32,
fermion alone +0.00262 / +0.00143 / +0.00073 (the GC158 anti-Einstein thin-box result). The finite part also turns to
the Einstein sign once the scalars are added, on the fine lattice and in the continuum; on the coarse C32 it does not.

## What this does and does not show
- Shows: one counting rule ("4 real scalars per Dirac field, same geometry, no spin transport") removes the
  uniform-strain/graviton-mass problem and the need for PV there, and gives an attractive cutoff-scale k² term.
- Does not show: that the boson multiplet is derived (GC174W leaves the event-centred design open; this is a
  hypothesis for it); Lorentzian dynamics; a matter source; wide boxes (thin transverse box 2 only); the size of G
  (cutoff-dominated, so it scales with the spacing). The sign rests on a lattice-scale imbalance (scalars 1.55× the
  fermion), so a different Wilson form could change it (compare GC89: flat-equivalent regulators gave opposite signs).

## Cost and platform
Boson production on Richard's PC: 6.41 core-h of the 10 approved, 45 tasks, no errors, 8 workers (5 at L 128, 3 at
L 256), peak ~6.4 GB; Windows 11, Python 3.13.2, numpy 2.2.4, scipy 1.16.1 (commit 248c3808). Fermion values reused from
EX-GC158 (PC). Cloud: dev check ~0.13, cost test ~0.06, gates 0.05, continuum 0.04 core-h (Linux, Python 3.13.18,
numpy 2.5.3, scipy 1.18.1).

Reproduce from the repo root: `python src/exgc174x_score.py`, `python src/exgc174x_recompute.py`,
`python src/exgc174x_cont.py 8 16 32`, `python src/exgc174x_gates.py`; production `python src/exgc174x_run.py run`.

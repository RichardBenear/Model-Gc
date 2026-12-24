# EX-GC180 T2 — can a Euclidean sum over geometries be dominated by flat geometry? (answered from records)

**PI CLOSED 2026-12-24 16:09 UTC ("close 180"; covers the design notes, T1, T2, R0, R0b, R0c, R0d and the entropy-route note).**

2026-12-24 · EXPLORATORY desk record · Claude · Counted-Vacuum Model (CVM), our construction · PI closure pending.
Design: [spec/EX-GC180_design.md](../../spec/EX-GC180_design.md), test T2. Richard asked for the T2 plan (13:56 UTC);
writing it showed the committed GC129 records already answer the question. He chose "Record T2, design real time" on
a decision card (14:03 UTC). No new computation.

## Result

**No. In a Euclidean sum with the matter determinants as the only weight, flat geometry is not the most likely
configuration, so a Euclidean sum cannot be the mechanism.** The weight is Π_f det(D_f + m_f)^{c_f} = e^{−W}. It is
positive for every configuration once fermions come in ±m doublets (GC178). Along conformal (scale-type) directions the
counted vacuum cost W *falls* below flat:

- GC129's NI family (the homogeneous mode rotated into a profile, cell volume fixed) costs −0.350 of the tensor
  stiffness at amplitude 0.05 (EH −1/3);
- by amplitude 0.6 the cost per amplitude² is 4.5% more negative still (growth 1.0452, EH 1.0454);
- P17's static Hessian has 63 negative directions out of 126 at 64 layers.

So e^{−W} grows as the geometry moves away from flat, and the Euclidean ensemble is pulled to large conformal
distortions. That is GR's conformal-factor problem, here reproduced by the counted vacuum with no gravity action put in.
Whatever the lattice does at larger amplitude, the outcome is the same. If the cost keeps falling (EH: the per-amplitude²
cost grows like 2 I₁(A)/A, so the total is unbounded below), the sum diverges. If discreteness bounds it, the sum is
dominated by a collapsed, lattice-scale configuration. Neither is flat space.

## Why this was not run

A large-amplitude map with the GC129 engine (amplitudes 1–4, about 0.25 core-h each) would only show which of the two
failures the lattice picks. The PI chose not to run it.

## Consequence for the design

The mechanism has to be a real-time (causal) history sum, or a Euclidean sum made well-defined by causality, as CDT
does. That is the subject of [spec/EX-GC180_realtime_design.md](../../spec/EX-GC180_realtime_design.md).

## Addendum 1 (2026-12-24, after Codex review `review/EX-GC180_codex_review.md`)

T2 is a **strong conditional warning, not a no-go** for Euclidean history sums. The records show that construction A's
determinant-only weight (with PV and LNO) has a negative cost direction along the conformal mode, so a flat
configuration is not a local maximum of that weight in that direction. They do not measure what the proposed random
history ensemble does. Its measure, support, multiplicities and subtraction differ. A bounded cost could favour other
smooth or non-flat configurations, not necessarily collapse. The reading above is kept as written and is qualified by
this addendum.

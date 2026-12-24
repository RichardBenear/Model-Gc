# EX-GC180 R0c: one physical flavour on the 4D spacetime lattice, no PV partners (EXPLORATORY, desk, records only)

**PI CLOSED 2026-12-24 16:09 UTC ("close 180"; covers the design notes, T1, T2, R0, R0b, R0c, R0d and the entropy-route note).**

Date 2026-12-24. Go-ahead: "add the corrections then go ahead with the one flavour check" (Richard, 15:14 UTC). No new
compute: the committed GC132 per-mass records already hold each flavour's kernel. CVM, our construction. Code
`src/exgc180_r0c.py`, `src/exgc180_r0c_recompute.py`; records `EX-GC180_R0c.json`, `EX-GC180_R0c_recompute.json`.

## Conclusion first: my reading failed

I suggested that a spacetime cutoff, unlike a space-only one, might give GR's conformal sign from one positive-norm
flavour, without PV partners. **It does not.** One flavour of construction A on the 4D (Euclidean, time counted like
space) lattice gives a **positive** scale-scale coefficient, aa ≈ +5.1 to +5.3 (EH −6). It also gives a large lapse term
(NN ≈ 3.4, EH 0) and a large clock-scale term (Na ≈ 1.0, EH 0). Its kernel is almost entirely non-covariant (gauge
residual 0.96, where 0 is diffeomorphism-invariant). The result is the same at every mass 0.05–0.6, on boxes L 20, 24
and 28, and at both scales.

The Einstein structure appears only as the PV conditions are imposed, one by one:

| weights (s = 1, L 20) | a77 (tensor) | NN | Na | aa | gauge residual |
|---|---|---|---|---|---|
| one flavour, m 0.1 | 0.1316 | 3.374 | 1.000 | **+5.095** | 0.963 |
| STr m⁰ = 0 (m 0.1, 0.6) | 0.00539 | 0.647 | 0.038 | −0.379 | 0.424 |
| STr m⁰ = m² = 0 (0.1, 0.3, 0.6) | 0.000294 | 0.0013 | −0.0032 | −4.953 | 0.073 |
| STr m⁰ = m² = m⁴ = 0 (0.1, 0.2, 0.4, 0.6) | 0.0000591 | 0.0055 | −0.0006 | −5.841 | 0.012 |
| design A (GC132/179) | 0.000309 | 0.0013 | 0.0024 | −5.681 | 0.024 |
| Einstein–Hilbert | — | 0 | 0 | −6 | 0 |

## Reading

- A single flavour's response is dominated (about 400 times the PV-weighted tensor stiffness) by the cutoff-scale
  lattice terms, which carry the mass-independent Λ⁴ and Λ² parts. On the hypercubic spacetime lattice those terms are
  not covariant, and their homogeneous part has the wrong (positive) conformal sign and a lapse kinetic term.
- GR's −6 comes from the part left after STr m⁰ and STr m² cancel, the m² ln m² piece. So in construction A the
  Einstein sign of the conformal mode and covariance arrive together, and **both need the sign-alternating weights**. A
  spacetime cutoff does not remove Codex's obstruction. It moves it: the physical flavour's cutoff terms must cancel
  against something with the opposite weight.
- This gives the open question a precise form. The cancellation needs weight −1 contributions to ln det. A **physical**
  boson enters the Euclidean ln det with the opposite sign to a fermion, so STr m⁰ = 0 with real bosons is ordinary
  boson/fermion counting (as in GC174's four scalars per Dirac field). Codex's review shows a physical boson's
  Born–Oppenheimer inertia is still positive. How these two statements fit together (a negative weight in the
  Euclidean action, but positive real-time adiabatic inertia) is the next thing to settle, by desk work, before any rule
  is designed. My expectation, not checked: the Euclidean k = 0 coefficient is not the adiabatic inertia of a ground
  state, because a Euclidean time derivative also includes non-adiabatic (pair-creating) contributions.

## Checks

- **Separate route.** The quadratic form of `exgc132_score.make_form` (10-tensor extension, projection inside the form)
  at a time-like momentum reproduces every coefficient to ≤ 3e-15. The two routes share the GC132 records and `S.kern`.
- The design A row reproduces GC179 (aa −5.68, NN 0.0013, Na 0.0024).

## Deviations and limits

- **I looked before freezing.** No forecast was frozen: I printed the per-flavour values (a quick probe of the committed
  records) before writing the LOG row. In the chat message proposing the check I had stated both outcomes without
  predicting either. The LOG row is post hoc and says so.
- The STr m⁰ = 0 and STr m⁰ = m² = 0 ladders reuse construction A's PV masses with new weights. They are diagnostics,
  not new vacua. The ladder with four masses solves the three conditions without design A's three physical flavours.
- Euclidean lattice, k = 0 coefficients only; real-time continuation is assumed here, as in GC179. Only the
  per-flavour **uniform subtraction** (uni_inv) of GC132 is applied. That removes the k-independent term, but the
  cutoff-scale k² terms remain, and they are the point of this check.

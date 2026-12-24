> Archived as written on 2026-12-24 (before the decision card). It froze no numerical forecasts. Stage A was computed in the same hour, before this file was committed; Stage B was later dropped as a duplicate of GC129 N4 (see the note).

# EX-GC179 proposal (draft, not run) — must a counted box of matter expand?

Claude, 2026-12-24. Open question 2 of RESEARCH_ROADMAP.md: why must geometry respond to matter (sourcing and dynamics).
Counted-Vacuum Model (CVM), our construction. Nothing here has been run.

## Where question 2 stands (from the records)
- **Growing constraint modes.** GC132/GC135: on the labelled lattice the would-be constraint modes grow at ~0.18 c k (s = 1),
  0.09 (s = 1/2), rate ∝ sqrt(relabelling residual) ∝ s. The random intrinsic substrate is relabelling-invariant sample by
  sample (GC141: residual ≤ 1.3e-8 after PV sums), so by GC132's own scaling it has no such growth. A real-time test on the
  random substrate is out of reach (GC147-154: boxes of ~30+ needed even for the static Einstein term). So this half is
  argued, not measured, and measuring it is not affordable now.
- **Sourcing.** P17 (Codex): a static periodic solution with a clock source exists only if the box's mean shape is held by
  hand. P18 (Codex): real positive matter makes it worse: its mean clock load is at least half its energy, which no static
  vacuum response can cancel.
- **My reading of P18.** This looks like GR's own rule, not a CVM failure. In linearised GR on a flat periodic box the
  Hamiltonian constraint has only spatial derivatives, so a uniform positive density has no static solution; GR resolves
  it with a time-dependent scale factor (Friedmann, 3H² = 8πGρ, which is second order in the metric). GC34T (Y1 era,
  continuum only) already benchmarked this periodic-mean constraint. GC132's measured lapse time stiffness (≤ 0.13% of the
  tensor's) says the CVM has the same constraint structure. So the P17/P18 "missing force" may be the missing expansion.

## Proposed study
- **Stage A (desk, ~0 core-h).** Write the P18 obstruction as the linearised Hamiltonian constraint and check, from the
  committed GC132 kernel at momentum along the time axis, that the CVM's uniform-in-space sector has EH's structure (lapse
  with no time stiffness, conformal term with GR's sign, one G with the tensor).
- **Stage B (~0.5 core-h, needs your go-ahead).** Compute the CVM's own action for a homogeneous metric N(t), a(t) with the
  GC129 nonlinear engine (time is counted like space, so a profile along t is a planar profile rotated), at amplitudes up to
  ~0.5. Compare with GR's minisuperspace action −(3/8πG)∫ a ȧ²/N dt with G fixed in advance from GC129/134 (no fit). Then
  add a counted rest load (dust) and test whether the lapse condition gives 3H² = 8πGρ. A feasibility check of the engine
  comes first. Tolerances would be frozen in the plan before running.
- **What it would mean.** Pass: a counted box of matter cannot stay static; the vacuum forces it to expand or contract at
  GR's rate with Newton's G. That is the cleanest "geometry must respond to matter" statement, and it removes the P17/P18
  blocker. Fail: the uniform sector carries a non-Einstein term, a concrete defect to chase.
- **What it would not answer.** Why geometry extremises the total counted cost at all (the deeper mechanism layer). That
  needs a microscopic rule (option B on the card).

## Prior-work check
- Question: does the counted vacuum's homogeneous (uniform-in-space) sector give GR's Friedmann response to uniform matter
  with Newton's G, and is that what P17/P18's missing mean force is?
- Searches run: `build_catalog.py --search` constraint; Hessian; reaction; stress; matter source; sourcing; mean shape;
  homogeneous; cosmolog; expansion; minisuperspace; "scale factor"; Laue. Also grep -ril friedmann over results/spec/review/archive.
- Closest earlier studies:
  - GC34T (PI CLOSED): continuum next-order Bianchi identity and periodic mean-density constraint, Friedmann benchmark in the continuum, not the CVM.
  - GC132/135 (PI CLOSED): CVM kernel in the x–t plane; lapse is a constraint (time stiffness ≤ 0.13%); constraint modes grow ∝ s on the labelled lattice.
  - GC159-P17/P18 (Codex, closure open): static periodic solution needs the mean shape held fixed; positive matter adds a mean clock load ≥ E/2 the static vacuum cannot cancel.
  - GC127/129/134 (PI CLOSED): one G for clock, space and tensor in static responses (0.996).
  - GC141 (PI CLOSED): random 4D substrate relabelling residual ≤ 1.3e-8.
- What is new: the CVM's own homogeneous, time-dependent action at finite amplitude, and the Friedmann constraint with G fixed in advance; reinterpretation of P18.
- Could existing data answer it? Partly (Stage A from GC132 records; Stage B needs new runs).
- Would the result change our direction? Yes: it decides whether the sourcing blocker is real.
- Class: discovery (Stage B), reinterpretation of existing data (Stage A).
- Recommendation: run Stage A now, Stage B after your go-ahead.

# EX-GC172 plan: a boson ring as the fermion ring's regulator (EXPLORATORY)

Our construction. Written 2026-12-22 by Claude at the PI's request ("yes, do your suggestion", 22:41 UTC). This is a
plan only. Nothing has been run, and no compute has been approved.

## 1. Question

EX-GC170/171 removed the Pauli-Villars regulators from the ring model. A true spinor that follows its cell's
winding-2 shape cycle gets the half-turn twist, so each site carries a tower of n fermion modes with masses
m_j = 2t|sin((2j+1)pi/2n)|. Without regulators, nothing cancels this tower's lattice-scale vacuum terms (tadpole,
lapse mass, cosmological term).

The PI asked whether a second ring could do the cancelling. The candidate is a **boson ring** of the same n and hop
on the same cell, made of a real field whose components match the fermion's. A 2 pi rotation gives a boson +1, so
the same shape cycle leaves the boson ring untwisted: m_j^B = 2t|sin(j pi/n)|. This is the Scherk-Schwarz pattern.
The PI's alternating-ring version (fermion and boson sites, joined by a fermionic link) has the same spectrum (half
the sites each), so this plan covers it too.

**The question:** does the paired vacuum keep an attractive, finite lapse stiffness K_N (G > 0) once its vacuum
terms cancel?

## 2. Prior-work check

`python tools/build_catalog.py --search` with "Scherk", "supersymm" and "boson" (2026-12-22). There is no prior
ring-pair study. The relevant earlier work:

- GC108-111 (all PI CLOSED): a boson-fermion counted vacuum in the 4D Whitney sea. Spectra with STr 1 = STr M^2 = 0
  gave an isotropic tensor sector and one G within 2% of GR.
  - Calibration from the GC110 records (mu = 0.05, a = 0.9, L 28-32): K_N = 1.650e-4 (A) and 4.42e-5 (B).
    Their STr m^2 ln m^2 values are 3.676 mu^2 and 0.964 mu^2. So K_N = c STr m^2 ln m^2 with c = 0.0179 (A) and
    0.0183 (B).
  - The sign rule follows: **K_N > 0 requires STr m^2 ln m^2 > 0, which means the bosons must be heavier on
    average.**
- GC85-90: the counted vacuum's lapse stiffness, tadpole and mass. GC170 option 5: deformation modes as partners
  fail the count (STr 1 = -11). GC164/171: the ring tower and its twist.

## 3. Desk result (seconds; computed while writing this plan)

For the twisted fermion tower and the untwisted boson tower with the same n and t:

- STr m^(2p) = 0 for every p = 0 to n-1 (checked numerically at n = 4, 8, 12). Every analytic, lattice-scale term
  cancels to high order with no tuning, so the tadpole and vacuum energy cancel.
- The non-analytic term that sets G does not cancel, and it has the **wrong sign**. STr m^2 ln m^2 at t = 0.5 is
  -0.1398 (n 4), -0.0600 (6), -0.0334 (8), -0.0147 (12), -0.0082 (16), -0.0021 (32). That is about -2.1/n^2.
  The boson tower includes a massless mode and is lighter on average.
- The next term, STr m^4 ln m^2, is +0.033 (n 4), +0.0054 (6), +0.0016 (8). That is 24%, 9% and 5% of the
  leading term, so the leading-term estimate is rough at n = 4 and good from n = 6.
- Changing the boson hop by 2-10% breaks STr M^2 = 0, which brings back the lattice-scale terms, and it makes the
  sign more negative. Within the ring construction, swapping which tower is twisted is ruled out by spin-statistics.

**Desk forecast:** the paired rings cancel the vacuum terms but give an anti-gravitating (wrong-sign) lapse stiffness,
about -0.0179 x 2.1/n^2 per site. That is -6e-4 at n = 8. The bare fermion tower has the opposite trade: positive
stiffness, but with the uncancelled lattice-scale tadpole of n massive flavours (GC85-90).

## 4. Stage A: lattice check of the sign (draft forecasts, to be frozen before any run)

**Rule.** Each ring mode is one flavour of the GC108 Whitney counted sea at mass m_j, with fermion weight +1 and
boson weight -1 per matched multiplet, exactly as in GC108. Using the GC108 Dirac-Kähler sea as the lattice stand-in
for the spinor's 4D response is an assumption. The non-analytic coefficient is universal per degree of freedom;
GC118 is the spinor cross-check.

- Rings n = 4, 6, 8. The lightest non-zero mass is 0.195, which converges fast on the mapped grid.
- Distinct masses: 9 fermion and 7 boson values (the n = 4 and 8 bosons are shared), plus m = 0.
- Lapse response at q = 0.02 (K_N) and q = 0 (tadpole), using `exgc108.respEw`, a = 0.9, L = 16, 20, 24.

**Gates:**
- G1: the engine reproduces one GC110 record to 1e-10.
- G2: every flavour is converged between L = 20 and 24 to below 3% of |K_N(paired)|. The cancellation is about
  1e-4 of a single flavour (GC109 lesson), so this needs per-flavour accuracy of about 1e-6.
- G3: the massless boson flavour is converged in the same sense. This is the main risk: at m = 0 the mapped grid
  loses exponential convergence. If G3 fails, n is reported as unresolved and nothing about it is scored.

**Forecasts:**
- F1: K_N(paired) < 0 at n = 6 and 8 (and n = 4 if resolved).
- F2: K_N(paired) / (0.0179 STr m^2 ln m^2) lies within 0.8-1.2 at n = 6 and 8. Sign only at n = 4.
- F3: the paired tadpole (uniform lapse response) is below 1e-3 of the bare fermion tower's.
- F4: the bare fermion tower has K_N > 0 and a tadpole larger than its K_N.

**Cost:** GC110 records give about 22/44/87 s per mass at L 16/20/24 (lapse x and uniform). That is 17 masses x
about 150 s, or about 0.7 core-h. Request a cap of 1.0 core-h with an own stop at 0.8.

**Reading:** if F1 holds, the ring regulator idea fails on the sign of gravity. Twisting makes bosons lighter, so
any Scherk-Schwarz pairing gives G < 0. Rescuing it would need a boson-heavy mass split from somewhere other than
the twist, which is tuning again. If F1 fails, the desk rule is wrong for lattice-scale towers, which would itself
be worth recording.

## 5. Not covered

What fixes n and t; localized particles; the alternating ring's fermionic link (no geometric meaning yet); the
massless boson's long-range force (moot if F1 holds).

## 6. Stage A frozen pre-run specification (2026-12-22, PI go-ahead "run the stage A", 23:03 UTC)

Cap 1.0 cloud core-h (as requested in section 4); own stop 0.8. Driver `src/exgc172.py`, scorer `src/exgc172_score.py`.

- Masses (t = 0.5): fermion m_j = |sin((2j+1) pi/2n)|, boson m_j = |sin(j pi/n)|, j = 0..n-1, n = 4, 6, 8. Weight +1 per
  fermion mode and -1 per boson mode (GC108 convention W_B = -W_F at equal mass). 13 distinct masses including 0.
- Per-flavour lapse stiffness D(m, L) = (Pi_x(q) - Pi_uni) / q^2, with q = 0.02 along x, the GC108 LAPSE tensor,
  rule W, mapped grid a = 0.9 (exactly as exgc110). K_N(paired, n, L) = sum of weight x D. Bare tower = fermion modes only.
- Massless flavour: the single grid point where Ehat2 + m^2 = 0 (p = 0, and p + t = 0 for zero transfers) is dropped
  (weight 0), i.e. the zero mode of a massless field in a periodic box is excluded. Fixed before the run.
- Grids L = 16, 20, 24 for all masses; also L = 28 for m = 0.
- G1: the driver reproduces `results/EX-GC110/records/m0.100000_L20_a0.9_q0.02.json` (Pi_x and Pi_uni) to 1e-10 relative.
- G2 (per n): |K_N(paired, L24) - K_N(paired, L20)| <= 0.03 |K_N(paired, L24)|. If it fails, that n is unresolved
  and F1/F2 are not scored for it.
- G3: |D(0, L28) - D(0, L24)| <= 0.03 |K_N(paired, n = 8, L24)|. If it fails, all n are unresolved.
- F1: K_N(paired, L24) < 0 at n = 6 and 8 (and n = 4 if resolved).
- F2: K_N(paired, L24) / (0.0179 STr m^2 ln m^2) in [0.8, 1.2] at n = 6 and 8 (forecast values -1.075e-3, -5.97e-4);
  n = 4 sign only (forecast -2.50e-3).
- F3: |sum of weight x Pi_uni (paired)| <= 1e-3 |sum of Pi_uni (bare fermion tower)|, at L = 24, every n.
- F4: bare fermion tower at L = 24: K_N > 0 and |sum Pi_uni| > K_N, every n.
- Recomputation path: `src/exgc172_recompute.py` evaluates the same per-flavour responses by direct summation over the
  unmapped (a = 0) grid at L = 24 for the n = 4 masses only, as a shared-engine consistency check (not independent of
  the GC106 engine; the shared dependency is stated in the note).
- **Pre-run deviation (recorded before the production run, after G1):** G1 passed exactly (0.0 relative) but took 66 s
  at L = 20 on this container, 1.5x the GC110 timing. With L = 16 included the run would be about 0.9 core-h, above the
  own stop. L = 16 is used by no gate or forecast, so it is dropped: grids are L = 20, 24 for all masses, plus 28 for m = 0.

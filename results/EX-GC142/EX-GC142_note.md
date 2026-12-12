# EX-GC142 result: the photon's vacuum weakens the lapse stiffness (EXPLORATORY, cloud) — PI CLOSED 2026-12-12 19:16 UTC

Plan [spec/EX-GC142_plan.md](../../spec/EX-GC142_plan.md). Go-ahead 2026-12-12 18:37 UTC (card, cap 0.5 core-h).
Run 2026-12-12, cloud (Linux, 4 workers), **0.045 core-h**, 7 jobs, none failed. CVM, our construction.

**All gates (G1-G4), recompute checks (R1-R3) and forecasts (F1-F5) pass.**

- The counted photon's ground-state fluctuations give a **negative** lapse stiffness: K_gamma = -1.1940 (rule G)
  and -0.5971 (rule A) at L = 64. That is -24.6% (G) and -24.2% (A) of one Dirac-Kahler field's K (EX-GC90).
- It is fixed by the photon's own zero-point energy per site eps1 = 2.38760: K_G/eps1 = -0.50010, K_A/eps1 =
  -0.25010 at L = 64 (-0.50018, -0.25018 at L = 48). The deviation falls as 1/L^2 (|delta| L^2 = 0.411, 0.412;
  forecast window 0.36-0.46).
- K_A - K_G = eps1/4 exactly (to round-off), as the first-order account in the plan gives.
- No lapse mass term after local normal ordering (Pi0 of the fit 1.7e-6 at L = 64).
- One DK field plus one photon stays attractive: K_total = 3.664 (G), 1.874 (A), so G is about 1.33x the DK-only value.
- Separate full-3D real-space path (L = 8) agrees with the block path to <= 4.6e-11; eps1 matches the analytic flat
  spectrum to 8e-16; refitted K to 1e-15.

Reading. Under the counting rule the photon behaves like the continuum heat-kernel gauge field: it subtracts from the
induced stiffness. Its size is a fixed fraction of its zero-point energy, so in a field content with n_f fermion and
n_v gauge fields the net K scales as n_f K_DK - n_v eps1/2 (rule G). The static planar set-up has no analogue of the
Kabat contact term; that is untested here.

Records: results/EX-GC142/records/, EX-GC142_recompute.json, EX-GC142_results.json, ledger.json, run.log.

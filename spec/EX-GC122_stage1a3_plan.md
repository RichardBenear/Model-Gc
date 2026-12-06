# EX-GC122 Stage 1a3 plan: is the extended phase right once k0 is far enough below this engine's transition?

2026-12-06 | EXPLORATORY | Claude | Richard: "go ahead" (03:25 UTC) to the desk check plus a short run. CVM, our construction. Cloud, 4 workers, cap 1.5 core-h (in-run stop 1.4). Engine and settings as Stage 1a2 (`src/exgc122r_run.py`); only the job list changes.

## Desk check (done before this plan)

- **AJL's measure and action are the same as ours.** Their sum is Σ_T (1/C(T)) e^(−S_E) over unlabelled triangulations, with S_E = −k0 N0 + k3 N3 (hep-th/0011276 eqs. 3–5, read verbatim). Our chain samples unlabelled triangulations with e^(−S) (gate C2). So a convention difference does **not** explain the offset between our k0c ≈ 5.34 and AJL's 6.64. The "per-vertex weight" idea in the 1a2 note is withdrawn.
- **The published k0c is itself code-dependent.** Kommu's independent 2+1 code (arXiv:1110.6875, same action and measure) reports κ0c ≈ 3.3 and says the two results differ by about a factor of two for unknown reasons. This was read from a summary of the paper, not verbatim. Cooperman and Miller (arXiv:1305.2932) study the de Sitter phase at k0 = 1.00 and fit cos² profiles. So the location of k0c is not a reliable benchmark between codes. The phase structure and the shape and scaling of the extended phase are.

## Jobs (T = 64, ε = 0.002, extended start, sweeps as in 1a2)

- k0 = 3.5 and 4.0 at N3 = 16,000.
- k0 = 4.0 at N3 = 8,000 and 32,000.

## Frozen forecasts

| | Forecast |
|---|---|
| G1 | **Single blob with a stalk.** At k0 = 3.5 and 4.0 (N3 16k): cos² RMS < 5% of peak, and ≥ 10 slices below 5% of peak |
| G2 | **Scaling at k0 = 4.0** over 8k/16k/32k: width slope 0.34 ± 0.05, peak slope 0.66 ± 0.07 |
| S | **Gate.** For each run, fitted widths from the two halves of the measurement agree within 10%. If S fails, the forecasts using that run are unresolved |
| C1 | Valid manifold throughout (gate) |

Scoring code: `src/exgc122s_score.py`, which reuses the 1a2 summary and fit functions.

## Reading

- **G1 and G2 pass.** The engine reproduces the published extended phase once k0 sits far enough below its own transition. The 1a2 failures at k0 = 5 came from being near-critical. Stage 1b can use k0 ≈ 4.
- **G1 passes, G2 fails.** The shape is right but the scaling differs, so check before using volume fluctuations to calibrate G_eff in 1b.
- **G1 fails.** The extended phase itself differs from the literature. Stop and compare the move implementation in detail.

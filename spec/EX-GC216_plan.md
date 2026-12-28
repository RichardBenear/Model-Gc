# EX-GC216 — Can conservative interactions maintain phase coherence?

2026-12-27 · Codex · EXPLORATORY · Requested by Richard. Freeze before computation.

Prior search: 397 catalog entries and historical notes for phase locking, synchronization, coherence, nonlinear oscillators, Josephson, condensates and phase evolution. GC30A/B study two condensates and common speeds. GC38B, GC170 T3, GC188, GC192–193 and GC199–200 study clocks, cycle phases, heating and vacuum phases. GC210–214 study currents and pairing. GC215 found long beats. New test: can a single nonlinear field on the same graph topologies retain macroscopic phase order under static detuning, with an all-time bound? This is a candidate classical model with assumed time, not an existing CVM quantum vacuum Hamiltonian.

## Frozen design

Use every GC214 edge list (8 each N=12,20,32). Change variables explicitly from GC215 transverse edge modes to one complex canonical amplitude per vertex, total norm N. Graph Laplacian L divided by mean degree. Hamiltonian H = z†Lz + sum ε_i(ρ_i−1) + (g/2) sum (ρ_i−1)² where ρ=|z|². Evolution i dz/dt = ∂H/∂z*. Independent draws per graph from default_rng(216000+GC214 seed): uniform ε in [−0.5,0.5] then subtract sample mean, phase jitter uniform ±0.05 radians, random phase uniform ±π. Start all densities at one. Same starts for g=0 (linear control), 2, 8, 32. Uncoupled control L=0. No drive, dissipation or subsequent phase resets.

Compare R=|sum z|/N and phase-only order |mean exp(i arg z)|. For each start derive an all-time bound by completing the square: 1−R² ≤ (H_initial+||ε||²/(2g))/(N λ2) where λ2 is the first nonzero eigenvalue of L. If numerator < λ2, no site can reach zero or turn 90 degrees from the global mean (Cauchy bound on N−1 other sites). This stronger test certifies bounded relative phases without relying on sampled cycles. It is sufficient, not necessary.

- A. Jittered start g=32: forecast at least 20/24 certified R≥0.95 forever and at least 12/24 certified no slips by the stronger test. Expect all 24 sampled minima R>0.95.
- B. Primary comparison: jittered g=8 versus g=0. At least 18/24 gain ≥0.05 in late mean R, and at least 20/24 have late mean R≥0.95 and phase-only mean ≥0.95. Uncoupled late R below 0.5 on ≥20/24.
- C. Random start g=8: expect fewer than 6/24 attain both late means ≥0.95. Report all arms. These starts need not have matched energies.
- D. Reversible split integration (exact linear Laplacian and local phase substeps), dt=0.01 to 200, sample every 0.2 including endpoints, late window [100,200]. Max absolute sampled energy error per site <0.001 and norm error per site <1e−9. Rerun seed zero per size at half step: expect jittered late means R within 0.01 in each arm. Reverse jittered runs at t=2 to initial error below 1e−8. Compare to independent adaptive solver on first sample per size for jittered g=8,32 at t=2 (max amplitude error <0.003). Verify analytic bounds via independent graph reconstruction.

Keep failures. Distinguish coherence from spontaneous synchronization, an absolute clock, and GC215 persistent circulation. No quantum, gravitational or geometry claim.

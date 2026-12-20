# EX-GC159-O — Do the archived entropy and curvature coefficients balance?

2026-12-19 · CVM · Exploratory analytical reanalysis · ChatGPT / Codex · 0 simulation core-hours

**Conditional comparison.** At the one shared GC127 mode, the geometric term would oppose 1.05162 times the conformal energy term for a clock-only source after local normal ordering (LNO). Including the transverse stress of a static traceless source gives 1.04794. Leaving the uniform vacuum response in place gives the wrong sign. None of these numbers measures the entropy variation of a physical ball.

## Reconstruct the same mass spectrum

The published [GC120 scores](../EX-GC120/EX-GC120_results.json) use other regulator designs. I used [GC118 design A](../EX-GC118/EX-GC118_results.json) with the [GC127 scorer](../../src/exgc127_score.py) mass scale. In order of increasing mass, $m_i=0.05i$ for $i=1,\ldots,6$ and

$$
w=(1,1,1,-54/5,122/11,-181/55).
$$

These cancel moments of orders 0, 2 and 4. Following the [GC120 scorer](../../src/exgc120_score.py), sum $w_i(S_{i,\rm even}+S_{i,\rm odd})/2$ from the [individual planar records](../EX-GC120/records). Use files m0.050_N28_L160.json through m0.300_N28_L120.json, with chain length 160 through mass 0.15, 120 through 0.30 and 100 above. The second scale uses $m_i=0.10i$ with the same weights.

| Mass unit | Signed planar density $s$ | $4\pi F$ | $s/(4\pi F)$ | Continuum planar reference |
|---|---:|---:|---:|---:|
| 0.10 | 0.00462336186 | 0.00389113854 | 1.18818 | 0.00375979263 |
| 0.05 | 0.000992114494 | 0.000945859570 | 1.04890 | 0.000939948157 |

The stiffnesses are 0.000309646966777485 and 0.000075269113009813 from [GC118](../EX-GC118/EX-GC118_results.json) and [GC127](../EX-GC127/EX-GC127_results.json), also tabulated in [GC124](../EX-GC124/EX-GC124_results.json). Only the second row has the GC127 scalar response used below. The reference is $\sum_i w_i m_i^2\ln(m_i^2)/(12\pi)$. No coefficient was fitted. Two points suggest a cutoff contribution but cannot establish convergence.

At 0.05 the even and odd sums are 0.000992112745 and 0.000992116243. Repeating the arithmetic on the N=40 records gives 0.000992114483 averaged. This checks quadrature and cut parity. The absolute summands total about 5,328 times the net result, so common modelling errors and finite chain effects still matter. The [GC120 note](../EX-GC120/EX-GC120_note.md) discusses differences between the two lattice descriptions. The original GC120 scores stand.

## Match the factors of two

Use lattice units with $\hbar=c=1$. For the [GC159-N fixed spatial volume comparison](stress_entanglement_equilibrium.md), the leading geometric contribution is $-\eta I_R[\delta{}^{(3)}R]/2$ and the conformal matter contribution is $2\pi I_R[\rho]$. The same radial integral cancels for proportional profiles with nonzero integral. Define the opposition ratio

$$
B=\frac{\eta}{4\pi}\frac{\delta{}^{(3)}R}{\rho}.
$$

Balance would give one. This is a diagnostic derived from [Jacobson's hypothesis](https://arxiv.org/abs/1505.04753), never an input to the response.

* The [GC120 convention](../../spec/EX-GC120_plan.md) counts two Dirac tastes in the spatial Hamiltonian and four in the Euclidean engine. The formal four-taste area coefficient is $\eta=2s$. The corresponding stiffness comparison is $8\pi F$ for four tastes or $4\pi F$ for two.
* Treat the [GC116 response](../../src/exgc116.py) as a metric Hessian, with quadratic action $h^TK h/2$ and static source $\rho h_{tt}/2$. Multiplying both by two gives precisely the GC127 scorer convention. This assumes the usual metric coupling of physical energy. GC127 used an external source and did not independently measure this coupling for a quantum state.
* At $q=0.005$, use $\hat q^2=4\sin^2(q/2)$. In the subtracted solver the stored $C$ is one transverse component per source with the inverse $\hat q^2$ removed. Thus $\delta{}^{(3)}R/\rho=2C$ in the linearized planar readout. This uses the scorer's derivative convention, without measuring a discrete geodesic area. The raw solver instead requires $C=\hat q^2 C_{\rm raw}$. The trace-free four-volume projection in that solver does not itself hold a spatial ball's volume fixed.

Hence $B=sC/\pi$. For interpretation it factors as

$$
B=\frac{s}{4\pi F}\,(4FC).
$$

The control has $C=1/(4F)$. The stiffness cancels from the direct calculation, so the control supplies no fitted normalization.

| Response to energy alone | $4FC$ | $B$ |
|---|---:|---:|
| Tensor-normalized continuum control | 1 | 1.04890 |
| GC127 LNO, $C=3330.015319$ | 1.002589 | 1.051618 |
| GC127 raw, stored $C_{\rm raw}=-293531.17644$ | −0.002209 | −0.002317 |

Most of the discrepancy enters through the planar coefficient. Substituting the continuum planar reference would give 0.99632 with LNO. This sensitivity check does not improve the measured result.

## Stress and the earlier warning

A static planar source with zero longitudinal stress and vanishing Lorentzian trace has total transverse pressure $p_\perp=\rho$. With Euclidean source convention $+\rho h_{tt}-\sum_i p_i h_{ii}$ the projected source is $(\rho,-p_\perp/\sqrt2)$. Using the projected entries $a,b$ from GC159-N, multiply the energy-only ratio by $1+[a/(\sqrt2 b)]p_\perp/\rho$. This gives **1.047942 with LNO and −0.004625 raw**. This conserved traceless probe is closer to the conformal assumptions than dust. Neither probe establishes quantum-state admissibility. Whole-body stress cancellation cannot enforce this local result.

[GC39A](../EX-GC39A/EX-GC39A_note.md) found surface scaling and even a sign change under different volume prescriptions in an earlier scalar construction. That is a warning about the readout, not a failure of this fermion calculation. The present signed Pauli–Villars sum is not established as the entropy of a positive reduced state. A plane does not test the required ball scaling. The massive fields also need an independent modular response.

**Recommendation.** Before refining the 5% difference, derive whether the same counted vacuum can supply a positive spatial state and explain the uniform subtraction independently. If it can, compare the actual matter and geometric variations on moving geodesic balls at fixed proper spatial volume. Require a resolved range of radii with the expected $R^4$ response for smooth conformal energy in three spatial dimensions and check against $R^2$ boundary contamination. Keep the raw control. No stationarity, Einstein equation or value of G was imposed on the model. No new run, threshold, or closure.

# EX-GC73 — is the low-stress shortfall physics or lattice? Result

2026-11-29 | EXPLORATORY | PI CLOSED 2026-11-29 (Richard: "close 72 to 74.") | Claude | PI go-ahead 2026-11-29 15:53 UTC. 0.51 core-h (+0.32 for checks C2 and C3) of a 2 core-h cap. Linux cloud container, Python 3.13.18, numpy 2.5.3. Plan `spec/EX-GC73_plan.md`; code `src/exgc73.py`, `src/exgc73_checks.py`; scoring `src/exgc73_summary.py`. Our construction; not LaViolette's Model G and not Chain Theory.

## Conclusion

**Registered verdict: inconclusive.** The validation gate failed narrowly: the lattice version of the linear calculation sits 0.0018 below the measured R(4), against a tolerance of 0.0015.

The calculation still answers the question clearly, post hoc:
- **The continuum prediction has the same shortfall.** The continuum weak-field calculation, with continuum Dirac packets, GR's sources and no lattice anywhere, gives R_E(4) = 0.99327 for the m = 1.2 pair. The lattice measured 0.99225, so the continuum shows the same shortfall from 1. The registered rule would call that "physics" (within 0.002), had the gate passed.
- **It reproduces the whole mass pattern.** Continuum crossings are 4.63, 4.26, 4.05 and 3.94 against measured 4.65, 4.28, 4.06 and 3.95 for the base packets, and 3.82 against 3.84 for m = 1.2.
- **Continuum and lattice versions of the same calculation agree to 0.0003–0.0017 in R,** and the gap shrinks with resolution: 0.0015 in the base geometry, 0.0003–0.0007 in the larger one. Discretisation is not the cause of the shortfall.
- **The gate failure is a uniform offset.** It is the same, 0.0018 to 0.0021, for all seven packets. It belongs to the terms the linear calculation leaves out (order κ², retardation, box boundaries), not to any packet's stress or mass.

So the R = 1 "dust target" is not what weak-field gravity predicts for this observable, even in the continuum. The packets are extended and overlapping (the rest-force overlap factor alone is 0.95), and the moving ones are not boosts of the rest ones. On this evidence, λ = 4 in the lattice agrees with λ = 4 in the continuum weak-field theory to within about 0.002 in R.

## Gate and verdict (as registered)

| | Registered | Result | |
|---|---|---|---|
| V | LAT R_nom(4) and R_nom(3.7) within 0.0015 of 0.99329 and 1.00592 | 0.99149 (off by 0.0018), 1.00449 (off by 0.0014) | **FAIL** |
| Verdict rule, R_E | physics if \|R_CONT − 0.99225\| ≤ 0.002 | R_CONT = 0.99327 (off by 0.0010) | would be "physics" |
| Verdict rule, R_nom | the same against 0.99329 | 0.99176 (off by 0.0015) | would be "physics" |
| **Registered verdict** | | | **inconclusive (V failed)** |

## All packets (nominal normalisation; λ* from each version's own slope)

| packet | Π | measured R(4) | LAT R(4) | CONT R(4) | measured λ* | LAT λ* | CONT λ* |
|---|---|---|---|---|---|---|---|
| base m 0.45 | 0.214 | 1.01434 | 1.01258 | 1.01382 | 4.646 | 4.577 | 4.627 |
| base m 0.6 | 0.135 | 1.00777 | 1.00579 | 1.00733 | 4.277 | 4.205 | 4.255 |
| base m 0.8 | 0.082 | 1.00181 | 0.99985 | 1.00156 | 4.055 | 3.995 | 4.045 |
| base m 1.0 | 0.055 | 0.99801 | 0.99595 | 0.99764 | 3.945 | 3.892 | 3.939 |
| larger m 0.4 | 0.137 | 1.00885 | 1.00694 | 1.00763 | 4.316 | 4.247 | 4.269 |
| larger m 0.8 | 0.039 | 0.99767 | 0.99583 | 0.99654 | — | 3.893 | 3.913 |
| larger m 1.2 | 0.018 | 0.99329 | 0.99149 | 0.99176 | 3.841 | 3.804 | 3.816 |

- Measured minus LAT is 0.0018–0.0021 for every packet. CONT minus LAT is 0.0012–0.0017 in the base geometry and 0.0003–0.0007 in the larger one.
- The CONT dust intercept (larger geometry, line in Π, nominal) is 3.756.

## Checks

- **C1 PASS.** CONT rest force at t = 0 against the exact overlapping-Gaussian-sphere force: −0.40%.
- **C2.** Padding 4n against 3n changes R_E(4) by 3.6e-5 (within 3e-4).
- **C3.** A 0.25 sample step against 0.5 changes it by 5e-13 (within 2e-4).

## Deviations

- **D1.** The code's LAT v_E used the continuum relation (Σwk/ΣwE), which is wrong for the lattice dispersion: it gives 0.204 against the lattice's 0.195. The scorer therefore uses EX-GC72's measured lattice v_E for LAT's R_E. Gate V and both verdict rules use R_nom or CONT, which this does not touch.
- **D2.** The planned second path for the decisive number, a direct analytic sum at t = 0 and t = T, was not done. In its place: the scorer recomputes R and λ* from the stored components by a different route (λ* from R differences rather than stored coefficients; it agrees to 1e-3 in λ*), plus the C2 and C3 convergence checks. Shared dependencies: packet builders and kernels.

## What it means (post hoc, not scored)

- **The 66–72 calibration against R = 1 never tested λ = 4.** The weak-field theory itself predicts R ≠ 1 for these packets, and it reproduces the measured mass and stress pattern of λ*. Testing λ = 4 means comparing the lattice with this prediction, not with 1. On that comparison the lattice agrees at λ = 4 to within the uniform 0.002 that the linear calculation leaves out.
- **The remaining open item is that uniform 0.002 offset.** It is the same for every packet, so it is not stress. The likely sources are field nonlinearity at κ₀/2, retardation, or the box boundaries. Running the lowest-stress pair at a weaker field (κ₀/4) would separate the order-κ² part.
- **Mechanism.** This closes the λ-calibration thread for these packets. The shift coupling λ = 4 (GR's value) is consistent with the lattice, and the earlier "offsets" were properties of the observable. What gravity's mechanism needs next is not more calibration, but a body whose R = 1 target is exact (the bound knot), or a return to the mechanism questions.

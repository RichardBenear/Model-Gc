# EX-GC179 — Codex review of the homogeneous (Friedmann) sector

2026-12-24 · ChatGPT/Codex · PI-requested separate-author review · EXPLORATORY desk analysis; no new simulation or budget change. PI closure remains with Richard.

## Assessment

**Accept the numerical result and the reinterpretation of the uniform part of P17/P18, with qualifications.** The existing construction-A vacuum has an approximately Einstein-like homogeneous derivative sector in the tested regime. That makes it very plausible that the missing mean balance in a static periodic positive-matter calculation is a consequence of using the wrong background rather than a failure of the long-wavelength gravity mechanism. The study does not demonstrate actual dynamical expansion, an inhomogeneous solution, the same coefficient on the intrinsic random substrate, or the microscopic reason geometry must evolve.

Reviewed [GC179 note](../results/EX-GC179/EX-GC179_note.md), [plan](../spec/EX-GC179_plan.md), both analysis scripts and their committed outputs, [GC129](../results/EX-GC129/EX-GC129_note.md), [GC132](../results/EX-GC132/EX-GC132_note.md), [GC121](../results/EX-GC121/EX-GC121_note.md), [P17](../results/EX-GC159/P17/README.md), [P18](../results/EX-GC159/P18/README.md), and the current roadmap/catalog/status.

## Independent arithmetic check

I read the 48 underlying axial and uniform response records from GC132/GC124 (six flavours, two scales, axial plus three uniform invariants), solved the PV moment system independently in units of the base mass, and directly projected the matrices onto the lapse, isotropic spatial scale and tensor directions. The PV weights in this convention are 1, 1, 1, -10.8, 11.09090909, -3.29090909. For the scale projection the diagonal basis coordinates are 1 for xx and sqrt(2) for (yy+zz)/sqrt(2). For each flavour subtract the zero-momentum invariant projection (NN: a; Na: 3b; aa: 3a+6b; TT: c) before weighting and dividing by q². Here a=Π_xx, b=(Π_xxyy-2a)/2, c=Π_xy/2. This direct calculation uses the same raw records, not fresh determinant measurements.

| Coefficient relative to TT | EH | s=1 (independent) | s=1/2 (independent) |
|---|---:|---:|---:|
| NN | 0 | 0.00133230 | -0.0000413088 |
| Na | 0 | 0.00235513 | 0.000505680 |
| aa | -6 | -5.68063519 | -5.93933850 |

The maximum absolute disagreement with GC179's reported normalized entries is 5.81e-6. The scale coefficient errors are 5.32% and 1.01% of EH. The tiny mixed entry is sensitive to large cancellations; its absolute error is small. This checks the extraction and not the original determinants or the assumed action. Scale s is the relative mass/momentum scale with the corresponding changed finite grid, not a literal halving of the microscopic spacing at fixed model parameters. Two scales support improvement but cannot prove a unique asymptotic scaling exponent.

I also independently derived the EH comparison for the GC129 NI family. Write its log metric as (f,-f/3,-f/3,-f/3), interpreting the varying normal axis as Euclidean time, f=A cos(qt). Then N=exp(f/2), a=exp(-f/6), Na³=1; the scale kinetic magnitude is proportional to f'² exp(-f), so the quadratic-amplitude-normalized growth ratio is the ratio of angular averages sin²(θ) exp(-A cos θ). Direct quadrature gives 1.045353378 for A=0.6 versus 0.05, confirming the EH target 1.04535. GC129's registered N4 result 1.04524 is very close. Its separate GC179 recomputation gives 1.04521. This is a genuine finite-amplitude check along the particular unimodular family, not a derivation of the entire nonlinear homogeneous action. GC129's absolute NI/TT ratio likewise improves from -0.350 at Lt12 to -0.341 at Lt14 versus -1/3, with the original grid-gate failure and other frozen misses preserved. I agree Stage B would duplicate N4.

## Correction: a turning point is not an Einstein static universe

GC179 correctly obtains the conserved first integral from the assumed Lorentzian effective action in the fixed-volume gauge, N=a^-3. Let C=3/(8πG). For conserved dust count, with coordinate-time derivative denoted by a dot,

    L = -C a^4 (dot a)^2 - ρ0 a^-3,
    H = (1/a) da/dτ = a² dot a,
    ρ = ρ0 a^-3,
    E = -C H² + ρ = ρΛ.

Here τ is proper time. Thus H²=(8πG/3)(ρ-ρΛ) as reported. The sign convention means the usual cosmological constant is Λ=-8πG ρΛ for this flat dust interpretation.

But the phrase "unless ρΛ is tuned to ρ (the unstable Einstein static universe)" should be corrected. The Euler–Lagrange equation of the very same Lagrangian is

    2C a^4 ddot a + 4C a³(dot a)^2 + 3ρ0 a^-4 = 0,

or, in proper time, dH/dτ = -4πGρ. At H=0 and positive dust density, dH/dτ is strictly negative, and (d²a/dτ²)/a=-4πGρ. Therefore the integration constant can make H zero at an instant (a turnaround), but cannot sustain a stationary flat positive-dust box. The conventional Einstein static dust universe requires positive spatial curvature and an appropriate positive Λ (see standard [Friedmann/acceleration equations and Einstein static solution](https://www.physics.ucla.edu/~yasuda/Lecture%20Notes/UCLA/physics128dis2025winter/Physics128_worksheet_week7_solutions.pdf)). That is not the flat torus being analysed. This correction strengthens the conditional no-static-flat-dust conclusion, rather than invalidating it. Expansion or contraction is conditional on initial data; no arrow of time or selected integration constant follows.

## Scope and interpretation

1. **The source problem is clarified, not completely resolved.** P18 explicitly compared a static signed density contrast with a positive rest-matter load. Its mean clock obstruction is consistent with the flat GR periodic constraint: a linear static deformation cannot supply an order-ρ uniform contribution; a time-dependent homogeneous background can supply a term quadratic in H. But P17 also had a mean anisotropic normal/shear-force residual. Isotropic Friedmann expansion does not by itself solve that component or the nonuniform stresses of P18. No localized matter solution on a dynamical background has been constructed.

2. **Near-zero clock time stiffness is measured, not exact in construction A.** GC132's lapse stiffness ratio is small and falls substantially, but remains nonzero in this extraction. The constant-metric cost was removed through LNO by definition. In GC129 the raw (no LNO) CN ratio was 0.70; the small constraint residual depends on the subtraction rule. The result is conditional on signed PV balancing and LNO. It does not yet explain why the fundamental vacuum is flat-direction neutral.

3. **No independent real-time dynamics.** The Lorentzian effective action, dust conservation and stationarity principle are assumptions in the interpretation. Rotation of the earlier Euclidean profile supplies a useful homogeneous reference, not a demonstration of real-time constraint preservation or the origin of motion. GC132/135 exhibited growing scalar/vector modes at finite spacing. GC141's tested relabelling invariance is encouraging, but by itself does not measure the homogeneous coefficient or prove freedom from every physical instability on random points.

4. **No transfer of one G to the new physical-cutoff model.** GC179 uses construction A, the earlier PV + LNO vacuum. GC174X/Y use a different event-centred boson/spinor construction. GC174Y explicitly failed its one-G conformal/tensor comparison. GC179 does not repair that failure, derive independent bosonic degrees of freedom, or settle the GC175 condensate mechanism. Keep the homogeneous result as a benchmark, not a reason to assume that a future microstructure inherits the same gravitational dynamics.

5. **Exploratory status.** No frozen numerical forecasts for 179A; the plan records that fact. Agree with reporting as a desk reinterpretation rather than scoring new confirmation. No reason to re-run the dropped Stage B or to treat it as a new independent discovery of the numerical coefficient.

## Disposition recommendation

Record the existing homogeneous derivative action as a strong conditional GR consistency check for the earlier construction. Amend the turning-point/static-universe sentence and qualify the roadmap/status wording "gives Friedmann" to specify the assumed Lorentzian continuation and restricted homogeneous ansatz. The no-static-box result addresses the uniform part of the old sourcing obstruction; the independent law causing the geometry to extremize/evolve remains the central mechanism question. The existing result is sufficient for this desk stage. No new run, plan or score proposed here.

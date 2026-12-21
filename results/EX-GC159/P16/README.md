# EX-GC159-P16 — Resolved vacuum profiles and constrained stationarity

2026-12-20 · CVM · EXPLORATORY · Design, implementation, runs and analysis by ChatGPT / Codex · PI closure open

**A sharp sheet costs vacuum energy on all four resolved boxes.** P15's negative result on two spatial steps does not generalize to this planar test. Wider deformations are cheaper, with the raw sign sensitive to shape. The positive cost on the restricted path does not establish stability. At precisely fixed event volume and clock, a change of spatial shape lowers both the vacuum and the scalar gap in the tested example. Counting leaves this variation available. No stable particle size or microscopic stationarity rule follows.

[P15](../P15/README.md) · [Results](results.csv) · [Engine](check.py) · [Scalar](sheet.js) · [Archive check](archive.py) · [Log](../../../archive/explore_LOG_to_2026-12-21.md)

## 1. Reconnect and verify

Keep [GC129](../../../src/exgc129.py) Design A, its spin correction, sign, six masses and signed Pauli–Villars weights, mapped transverse grid and local normal ordering by shape (LNO). Raw subtracts flat. LNO subtracts the average uniform determinant at each local shape. Do not add P12's illustrative gradient cost. Use periodic layers in one spatial direction and integrate the other two spatial momenta and fourth momentum. This is a sheet, unlike P15's tiny three-dimensional defect. Both spatial resolution and geometry changed. The difference cannot be assigned to the spin connection alone.

GC129's 64-layer CI sine at amplitude 0.05 and transverse grid 12 gives these per-site costs.

| Route | Raw | LNO |
|---|---:|---:|
| Original score | −1.37271e−8 | 2.09015e−9 |
| Recombined 34 individual records | −1.37271e−8 | 2.09015e−9 |
| Fresh calculation | −1.37271e−8 | 2.09018e−9 |

All differences from the original score are below the prospective absolute tolerance of 1e−12. The new engine uses the original Whitney matrices, connection and interpolation. On a diagonal metric the transverse Whitney factors separate, and the massless operator connects opposite form parities. Squared singular values of that block count each paired eigenvalue once. The maximum individual log determinant difference against direct GC129 at one generic momentum was 8.53e−14. The largest explicit flat check was 1.69e−14 per site or less. This is an implementation check with shared dependencies.

## 2. Shape and convergence

For periodic distance j from the centre use $a_j=\max(1-j/R,0)$, or replace it by $(1-\cos(\pi a_j))/2$ for rounded profiles. Set $v_j=-0.7(a_j-\bar a)/(1-\bar a)$. This fixes the centre depth and zero mean. It does not fix integrated matter or integrated deformation. The log metric is $(-2v,-2v,-2v,6v)$, ordered normal, two transverse directions and clock. The width parameter R is a half-width in steps. At R=1 only one layer differs from the compensating background.

The table shows **cost per transverse cell summed over layers, multiplied by 1,000**. Each row uses the finest grid for that shape. Positive means more energy than the stated reference.

| Profile | Grid | Raw 16 layers | Raw 24 layers | LNO 16 layers | LNO 24 layers | LNO 24 without spin correction |
|---|---:|---:|---:|---:|---:|---:|
| Sheet 1 | 20 | 4.3834 | 4.2622 | 4.4483 | 4.3649 | 5.1978 |
| Linear 2 | 20 | 0.9825 | 0.8546 | 1.0908 | 1.0282 | 3.2908 |
| Linear 3 | 20 | 0.3392 | 0.3737 | 0.5038 | 0.6348 | 2.5788 |
| Linear 4 | 20 | 0.1401 | 0.2065 | 0.3710 | 0.5669 | 2.2091 |
| Linear 6 | 24 | −0.1263 | −0.02574 | 0.2681 | 0.5675 | 1.9320 |
| Rounded 4 | 20 | 0.6739 | 0.4730 | 0.9316 | 0.8643 | 2.6448 |
| Rounded 6 | 28 | 0.01290 | 0.003517 | 0.4916 | 0.6752 | 2.4492 |

All listed signs meet the exploratory rule of sign agreement across both lengths and their two finest grids with less than 20% final grid change. In particular, raw rounded 6 at 24 layers changed from 4.365e−6 at grid 20 to 3.449e−6 at 24 and 3.517e−6 at 28. **Grid convergence does not imply box convergence.** The small raw values are strongly box dependent. At 24 layers the linear LNO cost is nearly level between 4 and 6, whereas at 16 it continues to fall. There is no resolved optimum. The spin correction reduces the cost substantially. The wider raw triangular ramp even changes sign when that correction is switched off.

## 3. What counting constrains

For the static plane there are three independent diagonal entries before fixing volume. Counting imposes one trace condition on the log metric. Even after fixing the clock, the remaining deformation

$$
h(\eta)=v\,(-2-4\eta,-2+2\eta,-2+2\eta,6)
$$

preserves the pointwise determinant for every real $\eta$. It also preserves the mean of every component here. The clock profile and cell counts alone cannot select $\eta=0$.

**Weak limit.** In the [GC134 estimates](../../EX-GC134/EX-GC134_results.json) let c, i and n be the CN, CI and NI coefficients in tensor units. The [GC129 scorer](../../../src/exgc129_score.py) gives the cross term $m=(i+16c/9-n)3/8$. At fixed unit clock the quadratic cost is

$$
Q(\eta)=i+2(m-i)\eta+(c+i-2m)\eta^2 .
$$

The last coefficient is −0.114166. The stationary value occurs at $\eta=-1.97286$, giving normal/clock 0.981909 and cost 1.00412 in tensor units. This is a maximum along the omitted direction. The reduced clock coefficient is positive. The independent GC127 archive projection also has opposite signs (+0.00301562 along P12, −0.0000742913 along the fixed-clock variation in P15's normalization). Thus a saddle survives counting. These are static curvatures, not a test of propagating instabilities. A stationary action principle would be extra dynamical input.

**Finite deformation.** At 12 layers, R=3 and depth 0.7, vary $\eta$ with the same v. At grid 20, centred differences around zero give the following unscaled derivatives per transverse cell.

| Step | Raw first | LNO first | LNO second |
|---|---:|---:|---:|
| 0.02 | −0.00137199 | −0.00270541 | −0.00319588 |
| 0.01 | −0.00137207 | −0.00270554 | −0.00319581 |

Grid 16 gives LNO first −0.00268587 at 0.01. Increasing $\eta$ to 0.25 lowers LNO from +0.000192288 to −0.000577526 and raw from +0.000207163 to −0.000182317. Both changes are allowed at fixed clock and volume.

The [P12](../P12/README.md) unit-mass scalar, at zero transverse momentum, uses normal conductances $\exp[(1+2\eta)(v_j+v_{j+1})]$ and fourth weights $\exp(-6v_j)$. Its lowest gap falls from 0.151208 to 0.141376 over the same interval. Its derivative at zero is −0.0451856 at step 0.01 and −0.0451841 at 0.02. Any fixed positive occupation per transverse cell adds a derivative of the same sign. No choice of positive occupation can cancel the vacuum slope there under this coupling. A sheet occupation is not a three-dimensional particle.

**Nonlinear ambiguity.** On the grid-20 vacuum LNO scan, costs in thousandths at $\eta=(-1.5,-1.25,-1,-0.75,-0.5)$ are (0.908, 0.816, 1.013, 1.160, 1.092). Continuity places a minimum inside the first three samples and a maximum inside the last three. Grid 16 gives both brackets too. These are restricted extrema of the subtracted vacuum. They do not establish two physical solutions. Matter, other independent variations and the subtraction choice can change them.

## 4. Decision

Keep the resolved sharp-sheet cost as a useful control. Drop the assumption that a positive cost under equal spatial stretching implies equilibrium. The next discriminating test is to follow the **stationary** shape branch connected to the weak solution as amplitude grows, allowing independent layer variations at fixed clock. Test the residuals of all those variations and monitor when the branch loses uniqueness. Compare with raw results and with matter stresses. Branch continuation is a diagnostic, not a derivation of why the vacuum would obey it. Defer a three-dimensional particle search until this issue is resolved. No entropy condition, Einstein equation or fitted G was used.

## 5. Reproduction and compute

Windows 11, Python 3.13.2, NumPy 2.2.4, one BLAS thread. The 79 profile/grid records total 210.86 process seconds across batches, plus 0.40625 seconds for the direct pilot and minor setup overhead. Approximately 0.059 local core-hours of the 2 core-hour exploratory cap. No cloud runs. No random seeds. [Source blob IDs](inputs.json) and [local batch hashes](SHA256SUMS) accompany the compact results. Local raw records are under the Model Gc workspace in gc159p16. The first two batches used equivalent earlier wrappers for zero eta. CPU and serialization may differ on regeneration. From the repo root put src on PYTHONPATH and run the following from this folder.

~~~text
python check.py 8,12 12,16,20 1,2,3 0
python check.py 16,24 16,20 1,2,3,4,6 0
python check.py 16,24 24 6 0
python check.py 12 16,20 3 -0.02,-0.01,0.01,0.02
python check.py 16,24 16,20 -4,-6 0
python check.py 64 12 0 0
python check.py 12 16,20 3 -2,-1.75,-1.5,-1.25,-1,-0.75,-0.5,-0.25,0.25
python check.py 16,24 24,28 -6 0
python archive.py
node sheet.js
~~~

Batch order is runs, more, fine, shifts, smooth, reproduce, scan, refine. Negative r denotes rounded profiles, zero the CI sine. Cost pairs in local JSON are spin on then off. CPU is cumulative within each batch. No previous verdict changed.

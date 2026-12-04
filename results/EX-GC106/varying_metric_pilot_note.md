# GC106 follow-up pilot — integrate the metric within the Whitney cell

## Why we ran it

Y1 supplies a staggered linearized Einstein–Hilbert action and gives gravity and the massless scalar the same lattice dispersion. Returning wholesale to that action would give a useful control while leaving the induction question open. The goal here was to keep the metric dynamics induced by the counted Dirac–Kähler vacuum and ask whether the metric's placement contributes to GC106's off-axis light-cone mismatch. [Y1 benchmark](../EX-GC34N/EX-GC34N_note.md) · [GC106 results](EX-GC106_note.md)

The side-by-side cube diagrams prompted the question. The cube center in GC106 marks two distinct objects. The spatial 3-form cochain is associated with the entire oriented cube, with the center serving as its drawn location. Removing that cochain would change the matter operator. The cell metric, by contrast, is sampled at the center and held constant during integration over the cell. A uniform move from center samples to corner samples would only change the common phase of each plane-wave vertex. The two transfer phases cancel in the quadratic response. Letting the metric vary across a cell changes the vertex itself, which gives a direct test of the sampling approximation. [Y1 diagram](../../paper/figures/Y1-staggered-cubic-lattice.png) · [GC106 diagram](../../paper/figures/GC106-Whitney-Hodge-cube.png)

## What the pilot changed

This exploratory calculation uses the GC106 engine at revision [4cb0644](https://github.com/RichardBenear/Model-Gc/commit/4cb0644ec0196dc06fc5ff36c6c64fcedffbd8ee), with $m=0.5$. It keeps the flat Whitney matter operator, metric strain normalization, and subtraction $\Pi_E(q)-\Pi_E(0)$ fixed. Instead of sampling the imposed plane wave at the center, it integrates its Fourier factor $e^{iq\cdot x}$ against products of Whitney basis functions inside each four-dimensional cell. The integration factorizes into one-dimensional Gauss integrals. The direct zero-transfer second metric variation uses the same constant Fourier component of the squared cosine in both prescriptions.

The constant-cell integration reproduced the GC106 mass vertex to $6.9\times10^{-16}$ and the varying-metric vertex at zero transfer agreed to $5.6\times10^{-16}$. The six- and eight-point Gauss rules agreed to $7.9\times10^{-15}$ in the vertex check. Those comparisons are maximum absolute differences on the script's validation input. The calculation compares temporal and spatial secants of the subtracted response at matched external momentum magnitude, with the internal momentum grid chosen separately. [Pilot script](../../src/exgc106_varying_metric_pilot.py) · [Raw results](varying_metric_pilot.json)

## Results

| Direction and check | Momentum magnitude | Internal grid | Constant-cell ratio | Varying-metric ratio |
|---|---:|---:|---:|---:|
| $[111]$, cross | 0.02 | $12^4$ | 0.74237 | 0.85435 |
| $[111]$, cross | 0.04 | $12^4$ | 0.74245 | 0.85447 |
| $[111]$, cross | 0.02 | $16^4$ | 0.74254 | 0.85489 |
| $[100]$, both polarizations | 0.02 | $12^4$ | 1 by time–axis symmetry | 1.00000 |

The varying-metric plus polarization along $[111]$ agrees with cross to within $4\times10^{-11}$ on the $12^4$ grid. The $16^4$ run repeated the cross polarization only. Its constant-cell comparison is the prior GC106 off-grid check at the same settings. The table reports square roots of spatial-to-temporal Euclidean response ratios.

Both coefficients are positive in every sampled varying-metric channel. At $[111]$, $|q|=0.02$, and $12^4$, the temporal coefficient falls from $0.18023$ to $0.04199$, and the spatial coefficient from $0.09933$ to $0.03065$. The temporal coefficient falls proportionally more. That closes about 44% of the original deficit from unity while leaving a deficit of about 15%.

## Interpretation and next comparison

The sample-and-hold approximation contributes materially to the tested body-diagonal mismatch even with the flat matter spectrum held fixed. This pilot does not establish a Lorentzian light cone, a common static and tensor coupling, or a full constrained gravitational sector. It uses one mass and two spatial directions.

The next comparison is to reconstruct the metric within each cell from Y1-style staggered components and then integrate the metric coupling against the same Whitney basis. This retains the Dirac–Kähler determinant as the source of the effective metric action. Compare with the smoothly varying metric run before introducing extra lattice changes. Keep physical strain normalization and the vacuum subtraction explicit. If a reconstruction gives a strain form factor $A(q)=1-\alpha q^2+\cdots$, carrying that factor through the quadratic response can shift the apparent leading stiffness by $-2\alpha\Pi_E(0)$. Report the raw uniform curvature and the temporal and spatial coefficients as well as their ratio.

Run the pilot from the repository root with:

```text
python -B src/exgc106_varying_metric_pilot.py
```

The script prints the checks and rewrites the pilot JSON. The committed JSON preserves the measurements from the original run.

# EX-GC133 Stage C plan: origin of the shared uniform-strain term (short check) — EXPLORATORY

Status: frozen before any computation (this commit). PI go-ahead 2026-12-09 22:38 UTC ("go ahead with the short
check"); cap 0.2 core-h as proposed, cloud. CVM, our construction. Claude: design, code, run, analysis.

## Question
Stage B found a PV-summed uniform-strain curvature on the regular (Freudenthal) lattice whose per-volume value falls
from 0.0189 (L 6) to 0.0026 (L 12), and a Poisson mean close to the lattice value. Post hoc I read it as a global O(1)
term (per volume ∝ 1/V). Is that right, or is it an exponentially decaying finite-size term plus an extensive density?

## Desk argument (forecast basis)
The regular complex is translation invariant, so W is a sum over L³ Bloch momenta of an analytic, periodic function
f_A(k) (per-momentum log det of the 26×26 Hermitian DK block: 1 vertex, 7 edges, 12 faces, 6 tets per cell). By
Poisson summation, Σ_k f_A(k) = V·a_A + (terms decaying like e^{−κL}), with κ set by the nearest complex
singularity of f (≈ the lightest mass, 0.5). A volume-independent O(1) term is impossible for an analytic f, so my
post hoc "global O(1)" reading should be wrong.

## Method (src/exgc133c.py)
Bloch blocks of M1, M2, M3, d0, d1, d2 from the Stage B regular complex (L 5 template), Hermitian block
H(k) = M D + m M Γ, W = −2 Σ_k [ln|det H(k)| − Σ_deg ln det M_deg(k)]. Strains ±0.05 (diag, off), masses and PV
weights as Stage B. K(L) = PV curvature per volume, central difference.

## Frozen forecasts
- C1 (gate): Bloch W equals the sparse Stage B engine at L 6 and 8, every flavour and strain, ≤ 1e-9 relative.
- C2 (exponential, not 1/V): with a = K(96), |K(L) − a| falls by at least a factor 10 from L 16 to L 24 and again from
  L 24 to L 32, in both channels. (1/V would give only a factor 3.4.)
- C3 (extensive density small): |a| ≤ 5e-4 in both channels (per flavour the density is 5.4–7.9).
- C4 (convergence): |K(96) − K(64)| ≤ 1e-6.
Reported: the decay rate κ from a fit of ln|K(L) − a| over L 12–40, and the continuum Casimir prediction for comparison.

## Consequence
If C2 holds, the Stage B "global O(1)" reading is withdrawn: the shared term is a finite-box effect that the lattice
enlarges, and both substrates' boxes (L 8, 10) were too small to see the extensive part. If C3 also holds, the
3D Hodge vacuum has no lattice graviton-mass density to remove, on either substrate.

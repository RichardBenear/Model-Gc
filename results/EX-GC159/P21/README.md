# EX-GC159-P21 — Can geometry supply P20's attraction?

2026-12-20 · EXPLORATORY · ChatGPT / Codex · one local worker · PI closure open

**There is a route to attraction by exchanging a geometric ripple. The current planar vacuum does not establish spontaneous mass generation.** The simplest direct coupling to a scalar mass vanishes exactly. A second route, exchange, has the attractive sign for positive-cost ripples. Its largest apparent effects occur in small boxes where the weak-fluctuation approximation fails. The complete P17 quadratic action also contains negative directions.

[P20 question](../P20/README.md) · [P17 background](../P17/README.md) · [Calculation](exchange.py) · [Raw data](results.json) · [Log](../../../archive/explore_LOG_to_2026-12-21.md)

## Two distinct ways of obtaining a scalar response

Use the two mean-free log metric fields from P17, $h=(B,-(A+B)/2,-(A+B)/2,A)$, and its GC129 spin connection, signed design A determinant and local subtraction by shape. Differentiate the **massless** probe operator with respect to each field. The metric preserves form parity, the exterior derivative changes it, and the spin term contains an odd number of Clifford factors. Thus every vertex $V_a$ is off-diagonal in form parity. Its trace against the identity mass matrix is zero, even away from zero momentum. Integrating out geometry cannot supply P20's direct scalar mean field in this contraction. This says nothing against a scalar term after exchanging fermion indices.

For a positive Gaussian covariance $G$ the effective action contains $-J G J/2$ for the vertex currents. In the exchange calculation the second-order expansion of the inverse probe operator gives an inverse-propagator correction $-\langle V S V\rangle$. Anti-Hermiticity gives $V(k,p)=-V(p,k)^\dagger$. With scalar part $S(k)\simeq m(k)/D(k)$ these signs give **positive feedback** for a positive covariance. This is a single-exchange linearization with bare vertices and a scalar projection. No fitted coupling or factor of 16 from a closed fermion loop is inserted.

## Normalization and assumptions

Use periodic normal length $n$ and a transverse normalization volume $T^3$ including Euclidean time. The test probe has antiperiodic transverse momenta in all three directions to avoid exact zero modes. The vacuum Hessian per transverse cell is computed using P17's independent mapped quadrature of order $L$, held fixed while changing $T$. This tests dilution of the spatially planar, static subset of modes. It is not a self-consistent finite-volume vacuum simulation.

For fixed transverse momentum the symmetric linearized gap matrix is

$$W_{pk}=\frac{\sum_{ab} G_{ab}(p-k)\,\mathrm{Re\,tr}[V_a(p,k)V_b(p,k)^\dagger]/16}{n T^3\sqrt{D(p)D(k)}}.$$

Here $D$ is the sum of P20's four positive Whitney squared momenta. The symmetrization uses $m(p)/\sqrt{D(p)}$. The Hessian comes from differentiating P17's gradient with a one-cell impulse and Fourier transforming. Vertex blocks come from the same impulse applied to the orthonormal operator, transformed on both momentum indices with unit ripple amplitude. Omit zero transfer under P17's fixed means. A largest eigenvalue above one signals a linear instability **only within the assumed closure**. There is no P20 contact-threshold comparison.

## Results

At $n=16,L=20$ the fundamental Hessian eigenvalues are −0.00014476 and +0.00002953. Every independent nonzero wave number has both signs. A real unconstrained Gaussian integral diverges. The table compares three choices, none derived as the unique physical fluctuation rule.

* **Positive** retains only positive eigenvalues of the Hessian in P17's A,B coordinates and inverts them. This projection depends on the choice of field coordinates.
* **Signed** inverts the entire saddle. It measures formal stationary response and has no probability interpretation.
* **CI** fixes $B=-A/3$ before inversion. This illustrates sensitivity to a shape constraint. It can give very large responses by nearly canceling opposite signs.

| T | Positive maximum | Positive at lowest transverse momentum | Signed maximum | CI maximum | Positive rms |
|---:|---:|---:|---:|---:|---:|
| 4 | 34.055 | 16.899 | 32.265 | 187.123 | 14.160 |
| 8 | 4.699 | 1.644 | 4.511 | 26.358 | 5.006 |
| 16 | 0.600 | 0.168 | 0.577 | 3.375 | 1.770 |
| 32 | 0.0753 | 0.0218 | 0.0725 | 0.424 | 0.626 |

The rms is $\sqrt{\sum_{q\ne0}\mathrm{tr}(G_+(q))/(nT^3)}$ for the two log metric fields with unit action weight. At both positive maxima above threshold the predicted fluctuations far exceed small perturbations. Even at 32 they are not parametrically small. At every displayed size the positive maximum selects transverse momenta $(\pi/T,\pi/T,\pi-\pi/T)$, placing the clock momentum close to the cutoff. The lowest transverse column still permits all normal momenta. Neither column measures a rest pole.

Only normal momentum transfers were allowed. Each such exchange carries the inverse transverse volume, with no compensating transverse transfer sum. The observed nearly eightfold decrease per doubling at large T is therefore expected. It cannot exclude mass generation from a full four-dimensional sum. Nor can one multiply this subset by the number of missing modes without their vertices, signs and stiffnesses.

## Checks and decision

At T=16 the positive maximum changed from 0.543 to 0.600 to 0.5995 as L increased from 12 to 16 to 20 at n=16. Halving the derivative step at L=16 changed it from 0.59996 to 0.60010. With n=24 and L=16 it was 0.566. The n=8 fundamental has two negative directions, contrary to the initial code assumption. The revised calculation retained this case and assigned zero positive covariance to that wave number. No eigenvalue was flipped to make it stable. CI is omitted if its quadratic cost is nonpositive for any mode.

**Recommendation.** Resolve which geometric variables can fluctuate before adding momentum directions. Use the existing quadratic kernel and its symmetry identities to test whether the negative mode is a coordinate redundancy, a constrained variable or a physical instability. A genuine constraint must follow from the CVM rule or its equations. Simply deleting the negative eigenvalue would choose the answer. Only a justified stable sector warrants a four-dimensional gap calculation with the same vacuum prescription. The massless probe here is external to design A. Backreaction of a generated spectrum on the signed determinant remains untested.

Run **python results/EX-GC159/P21/exchange.py** with **src** on PYTHONPATH. Requires NumPy, SciPy and [P17 model17.py](../P17/model17.py). Each best record contains the maximum eigenvalue, the three transverse indices for $(2j+1)\pi/T$, and the 0-to-1 matrix element. Lowest records omit the indices. The script uses reflection and transverse interchange symmetry. Final calculation 22.36 process seconds, plus preliminary checks and a 10.27 second initial sweep, within the logged 0.10 local core-hour cap. No cloud jobs or prior rescoring.

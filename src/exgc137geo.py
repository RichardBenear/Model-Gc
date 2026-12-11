"""Geometric integrals for metrics depending on x2 only (exgc137b.Metric): I_R = int sqrt(g) R, I_R2 = int sqrt(g) R^2,
I_Ric2 = int sqrt(g) Ric_ab Ric^ab, over the box [0,L)^d.  Finite differences in x2 (h), trapezoid in x2."""
import numpy as np


def curvature(met, z, h=1e-4):
    d = met.d; X = np.zeros((len(z), d)); X[:, 2] = z
    G = met.Gamma(X); Xp = X.copy(); Xp[:, 2] += h; Xm = X.copy(); Xm[:, 2] -= h
    dG = np.zeros((len(z), d) + G.shape[1:]); dG[:, 2] = (met.Gamma(Xp) - met.Gamma(Xm)) / (2 * h)     # dG[n, mu, l, a, b] = d_mu Gamma^l_ab
    # Riemann R^r_{s m n} = d_m G^r_{n s} - d_n G^r_{m s} + G^r_{m l} G^l_{n s} - G^r_{n l} G^l_{m s}
    Rm = (np.einsum('nmrns->nrsmn'.replace('nmrns', 'zmrNs').replace('nrsmn', 'zrsmN'), dG)
          - np.einsum('zNrms->zrsmN', dG)
          + np.einsum('zrml,zlNs->zrsmN', G, G) - np.einsum('zrNl,zlms->zrsmN', G, G))
    Ric = np.einsum('zrsrn->zsn', Rm); g = met.g(X); gi = np.linalg.inv(g)
    R = np.einsum('zsn,zsn->z', gi, Ric); Ricup = np.einsum('zas,zbn,zsn->zab', gi, gi, Ric)
    return R, np.einsum('zab,zab->z', Ricup, Ric), np.sqrt(np.linalg.det(g))


def integrals(met, L, nz=4001):
    z = np.linspace(0, L, nz); R, Ric2, sg = curvature(met, z); w = np.full(nz, L / (nz - 1)); w[[0, -1]] *= 0.5
    A = L ** (met.d - 1)
    return dict(I_R=float(A * np.sum(w * sg * R)), I_R2=float(A * np.sum(w * sg * R * R)), I_Ric2=float(A * np.sum(w * sg * Ric2)), vol=float(A * np.sum(w * sg)))

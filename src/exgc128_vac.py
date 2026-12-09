"""EX-GC128 Stage 2 engine: 1+1D Euclidean counted Dirac-Kahler vacuum on a torus (CVM, our construction).

W = -2 [log det(A1 + m^2 M1) - log det M1], A1 = d1^T M2 d1 + M1 d0 M0^-1 d0^T M1, i.e. -2 log det(Delta_1 + m^2),
which by the Hodge decomposition equals -[log det(D0) + log det(D1) + log det(D2)] for the three form degrees.
Counts: M0 = 1 per vertex, M2 = 2 per triangle (one event per unit area). M1 = Whitney (angles only).
Coordinates: column 0 = t (time), column 1 = x (space). Metric g = exp(eps cos(q x) sigma), traceless.
"""
import numpy as np
import scipy.sparse as sp
import scipy.sparse.linalg as sl
from exgc128_geom import Complex, periodic_delaunay, flip_to_delaunay, local_mats, local_from_metric

SIG = {"cv": np.array([[1.0, 0.0], [0.0, -1.0]]),   # clock vs space
       "sh": np.array([[0.0, 1.0], [1.0, 0.0]])}    # shear


def gfun_factory(eps, q, kind):
    def g(Y):
        a = eps * np.cos(q * Y[:, 1])
        out = np.zeros((len(Y), 2, 2))
        if kind == "cv":
            out[:, 0, 0] = np.exp(a)
            out[:, 1, 1] = np.exp(-a)
        else:
            ch, sh = np.cosh(a), np.sinh(a)
            out[:, 0, 0] = ch
            out[:, 1, 1] = ch
            out[:, 0, 1] = sh
            out[:, 1, 0] = sh
        return out
    return g


def points(sub, L, rng):
    if sub == "P":
        n = rng.poisson(L * L)
        return rng.random((n, 2)) * L
    if sub == "S":
        n = rng.poisson(L)
        xs = rng.random(n) * L
        t = np.arange(L) + 0.5
        return np.array([(ti, xi) for ti in t for xi in xs])
    if sub == "R":
        g = np.arange(L) + 0.5
        return np.array([(ti, xi) for ti in g for xi in g])
    raise ValueError(sub)


def logdet_abs(A, spec="MMD_AT_PLUS_A", sym=True):
    lu = sl.splu(sp.csc_matrix(A), permc_spec=spec, options=dict(SymmetricMode=sym))
    return float(np.sum(np.log(np.abs(lu.U.diagonal()))))


logdet_spd = logdet_abs


def operators(cx, gfun):
    Ploc = local_from_metric(cx.P, gfun)
    K, M, A = local_mats(Ploc)
    Kg, M1 = cx.assemble(K, M)
    return Kg, M1, A


def W_of(cx0, eps, q, kind, m, ret_parts=False, route="schur"):
    """route 'schur' (production): log det(D1+m^2) = log det(K+m^2) + log|det Z| - log det M1,
    Z = [[M1, sqrt2 d1^T], [sqrt2 d1, -m^2]] (Hodge: spec D1 = spec D0 u spec D2).
    route 'a1' (gate/recompute): log det(A1 + m^2 M1) - log det M1 directly."""
    g = gfun_factory(eps, q, kind)
    cx, nf = flip_to_delaunay(cx0, g)
    Kg, M1, A = operators(cx, g)
    d0, d1 = cx.d0, cx.d1
    m2 = m * m
    if route == "schur":
        F = d1.shape[0]
        Z = sp.bmat([[M1, np.sqrt(2.0) * d1.T], [np.sqrt(2.0) * d1, -m2 * sp.identity(F)]])
        ld = logdet_abs(Kg + m2 * sp.identity(cx.V)) + logdet_abs(Z, "COLAMD", False) - logdet_abs(M1)
    else:
        B = M1 @ d0
        A1 = 2.0 * (d1.T @ d1) + B @ B.T
        ld = logdet_abs(A1 + m2 * M1) - logdet_abs(M1)
    if ret_parts:
        return -2.0 * ld, dict(cx=cx, K=Kg, M1=M1, nflip=nf, area=A)
    return -2.0 * ld, nf


def base_complex(X, L):
    T, P = periodic_delaunay(X, L)
    return Complex(X, T, P, box=L)

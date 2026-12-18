"""EX-GC155 engine: the CVM 4D spinor construction (exgc139/exgc147: Delaunay-Voronoi weights, exact geodesics,
frame transport, Wilson term, mass x cell volume) on a REGULAR point set, solved exactly by Bloch decomposition.
Points: the rank-1 lattice x_j = P frac(j z / P^4), z = (1, 122, 159, 240), P = 4 (density 1, nearest-neighbour
distance 1.107; D4 would be 1.189 but has degenerate cells).  It repeats with period P in every direction.  For a
metric that depends on x2 only, a box (L, L, L, L) is a supercell (P, P, L, P) with Bloch phases in x0, x1, x3:
ln det K_box = sum over theta of ln det K(theta), theta_mu = pi (2 j + 1) / (L / P) (antiperiodic box).
CVM, our construction."""
import os
for _k in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS"): os.environ[_k] = "1"
import itertools
import numpy as np, scipy.sparse.linalg as sl
import exgc147 as F
P = 4; Z = np.array([1, 122, 159, 240]); d = 4


def cell():
    j = np.arange(P ** d); return (np.outer(j, Z) % P ** d) * P / P ** d


def supercell(L):
    """points of the (P, P, L, P) supercell (L a multiple of P)."""
    C = cell(); return np.vstack([C + np.array([0, 0, P * t, 0]) for t in range(L // P)])


def full(L):
    C = cell(); sh = np.array(list(itertools.product(range(L // P), repeat=d))) * P
    return (C[None] + sh[:, None]).reshape(-1, d)


def build(X, met, Lvec, cb=None):
    cb = F.Combi(X, met, Lvec) if cb is None else cb
    return cb, F.Geo(cb, X, met)


def thetas(Lt):
    n = Lt // P; t = np.pi * (2 * np.arange(n) + 1) / n; return list(itertools.product(t, t, t))


def set_bloch(g, th):
    """Wilson/hop phases: antiperiodic in x2, Bloch phase exp(i theta . o) for supercell crossings in x0, x1, x3."""
    o = g.off; g.sgn = np.where(o[:, 2] % 2 != 0, -1.0, 1.0) * np.exp(1j * (th[0] * o[:, 0] + th[1] * o[:, 1] + th[2] * o[:, 3]))


def logdet(K):
    lu = sl.splu(K.tocsc(), permc_spec='COLAMD'); return float(np.sum(np.log(np.abs(lu.U.diagonal()))))


def logdet_box(g, m, Lt):
    """ln det of the antiperiodic box with transverse size Lt (x0, x1, x3), from the supercell geometry g."""
    tot = 0.0
    for th in thetas(Lt): set_bloch(g, th); tot += logdet(g.operator(m))
    return tot

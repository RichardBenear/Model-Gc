"""EX-GC151: evenly spread points whose spacing follows the metric ("relaxed" points R).  Start from Poisson points
(fixed in coordinates) and take K gradient steps on a soft repulsion E = sum_pairs (1 - d/rc)^4 (d < rc), with d the
exact geodesic distance in the metric being probed.  Positions are then a smooth function of the metric, and for a
constant volume-preserving metric the result is (statistically) the linear image of the flat result: no built-in
shape, unlike hard-core points fixed in coordinates.  CVM, our construction."""
import numpy as np
from scipy.spatial import cKDTree
import exgc139 as N

RC, K, ETA = 1.15, 150, 0.05


def relax(X0, L, met, rc=RC, K=K, eta=ETA, ns=12):
    X = X0.copy(); GT = N.GammaTable(met, L); d = X.shape[1]
    for _ in range(K):
        T = cKDTree(np.mod(X, L), boxsize=L); P = np.array(sorted(T.query_pairs(1.25 * rc)), dtype=np.int64).reshape(-1, 2)
        P = np.vstack([P, P[:, ::-1]]); i, j = P[:, 0], P[:, 1]
        dx = X[j] - X[i]; off = -L * np.round(dx / L); xb = X[j] + off
        v, _, ok = N.logmap(GT, X[i], xb, ns)
        g = met.g(X[i]); gv = np.einsum('nab,nb->na', g, v); dist = np.sqrt(np.einsum('na,na->n', v, gv))
        w = np.where(ok & (dist < rc), 4 * (1 - dist / rc) ** 3 / rc, 0.0)      # -dphi/dd
        F = np.zeros_like(X); np.add.at(F, i, -(w / np.maximum(dist, 1e-12))[:, None] * gv)   # force on i = -dE/dx_i
        X = X + eta * F
    return np.mod(X, L)


def aligned(X, Xref, L):
    """X (wrapped into the box) moved to the periodic image nearest Xref, so small metric-driven displacements stay
    small (a point crossing the box edge must not jump by L)."""
    dx = X - Xref; return Xref + dx - L * np.round(dx / L)

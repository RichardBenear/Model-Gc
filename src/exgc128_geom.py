"""EX-GC128 geometry core: count-only DEC operators on Delaunay complexes (CVM, our construction).

Shared by Stage 1 (waves on a counted spatial substrate) and Stage 2 (1+1D Euclidean vacuum).
Counts: every vertex carries one unit v of area, every triangle v/2. Edges carry the Whitney
1-form inner product, which in 2D depends only on angles (conformally invariant).
"""
import numpy as np
import scipy.sparse as sp
from scipy.spatial import Delaunay


# ---------------------------------------------------------------- local triangle geometry
def embed(l01, l02, l12):
    """Planar coordinates of a triangle with the given side lengths (vectorised)."""
    x = (l01**2 + l02**2 - l12**2) / (2 * l01)
    y = np.sqrt(np.maximum(l02**2 - x**2, 1e-300))
    F = len(l01)
    P = np.zeros((F, 3, 2))
    P[:, 1, 0] = l01
    P[:, 2, 0] = x
    P[:, 2, 1] = y
    return P


def grads_area(P):
    """Barycentric gradients (F,3,2) and areas (F,) of planar triangles P (F,3,2), ccw."""
    J = np.stack([P[:, 1] - P[:, 0], P[:, 2] - P[:, 0]], axis=2)  # columns e1,e2 -> (F,2,2)
    det = J[:, 0, 0] * J[:, 1, 1] - J[:, 0, 1] * J[:, 1, 0]
    Jinv = np.empty_like(J)
    Jinv[:, 0, 0] = J[:, 1, 1] / det
    Jinv[:, 0, 1] = -J[:, 0, 1] / det
    Jinv[:, 1, 0] = -J[:, 1, 0] / det
    Jinv[:, 1, 1] = J[:, 0, 0] / det
    g1 = Jinv[:, 0, :]
    g2 = Jinv[:, 1, :]
    g0 = -g1 - g2
    return np.stack([g0, g1, g2], axis=1), 0.5 * det


LOCAL_EDGES = ((0, 1), (1, 2), (2, 0))


def local_mats(P):
    """P1 stiffness K (F,3,3) and Whitney 1-form mass M (F,3,3) on local edges (0,1),(1,2),(2,0)."""
    G, A = grads_area(P)
    Gm = np.einsum('fid,fjd->fij', G, G)
    K = A[:, None, None] * Gm
    I = np.array([[2, 1, 1], [1, 2, 1], [1, 1, 2]]) / 12.0  # int lambda_i lambda_j / A
    M = np.zeros((len(P), 3, 3))
    for p, (a, b) in enumerate(LOCAL_EDGES):
        for q, (c, d) in enumerate(LOCAL_EDGES):
            M[:, p, q] = A * (I[a, c] * Gm[:, b, d] - I[a, d] * Gm[:, b, c]
                              - I[b, c] * Gm[:, a, d] + I[b, d] * Gm[:, a, c])
    return K, M, A


# ---------------------------------------------------------------- complex bookkeeping
class Complex:
    """Triangle list T (F,3) of vertex ids, unwrapped coords P (F,3,2), canonical vertex coords X (V,2).
    box: None (open) or L (periodic square torus)."""

    def __init__(self, X, T, P, box=None):
        self.X, self.T, self.P, self.box = X, T, P, box
        self.V = len(X)
        self._edges()

    def _edges(self):
        F = len(self.T)
        a = np.array([e[0] for e in LOCAL_EDGES]); b = np.array([e[1] for e in LOCAL_EDGES])
        I = self.T[:, a]; J = self.T[:, b]                       # (F,3)
        if self.box is None:
            W = np.zeros((F, 3, 2), int)
        else:
            wi = np.round((self.P[:, a] - self.X[I]) / self.box)
            wj = np.round((self.P[:, b] - self.X[J]) / self.box)
            W = (wj - wi).astype(int)
        sgn = np.where(I < J, 1, -1)
        lo = np.minimum(I, J); hi = np.maximum(I, J)
        W = W * sgn[:, :, None]
        key = np.stack([lo, hi, W[:, :, 0], W[:, :, 1]], axis=2).reshape(-1, 4)
        uk, inv = np.unique(key, axis=0, return_inverse=True)
        self.E = len(uk)
        self.ekeys = uk
        tri_e = inv.reshape(F, 3); tri_s = sgn
        self.tri_e, self.tri_s = tri_e, tri_s
        ev = uk[:, :2]
        self.ev = ev
        r = np.repeat(np.arange(self.E), 2)
        c = ev.ravel()
        v = np.tile([-1.0, 1.0], self.E)
        self.d0 = sp.csr_matrix((v, (r, c)), shape=(self.E, self.V))
        r = np.repeat(np.arange(F), 3)
        self.d1 = sp.csr_matrix((tri_s.ravel().astype(float), (r, tri_e.ravel())), shape=(F, self.E))

    def assemble(self, Kloc, Mloc, wT=None, wM=None):
        """Global P1 stiffness (V,V) and Whitney mass (E,E), triangle-weighted by wT (stiffness) and wM (mass)."""
        F = len(self.T)
        wT = np.ones(F) if wT is None else wT
        wM = np.ones(F) if wM is None else wM
        r = np.repeat(self.T, 3, axis=1).ravel()
        c = np.tile(self.T, (1, 3)).ravel()
        K = sp.csr_matrix(((Kloc * wT[:, None, None]).ravel(), (r, c)), shape=(self.V, self.V))
        S = self.tri_s[:, :, None] * self.tri_s[:, None, :]
        r = np.repeat(self.tri_e, 3, axis=1).ravel()
        c = np.tile(self.tri_e, (1, 3)).ravel()
        M = sp.csr_matrix(((Mloc * S * wM[:, None, None]).ravel(), (r, c)), shape=(self.E, self.E))
        return K, M


# ---------------------------------------------------------------- Delaunay construction
def periodic_delaunay(X, L):
    """Coordinate Delaunay of a periodic point set on [0,L)^2: triangles with centroid in the box."""
    sh = np.array([(i, j) for i in (-1, 0, 1) for j in (-1, 0, 1)]) * L
    Xt = (X[None, :, :] + sh[:, None, :]).reshape(-1, 2)
    idx = np.tile(np.arange(len(X)), 9)
    # combinatorics from a tiny periodic jitter (makes degenerate, cocircular sets consistent across copies);
    # geometry uses the exact coordinates. Exactly cocircular diagonals have zero weight either way.
    jit = np.random.default_rng(12345).normal(size=X.shape) * 1e-7 * L
    Xj = (X[None, :, :] + jit[None] + sh[:, None, :]).reshape(-1, 2)
    d = Delaunay(Xj, qhull_options="Qbb Qc Qz Q12 Qt")
    S = d.simplices
    P = Xt[S]
    cen = Xj[S].mean(1)
    keep = np.all((cen >= 0) & (cen < L), axis=1)
    S, P = S[keep], P[keep]
    # ccw
    Pj = Xj[S]
    cr = (Pj[:, 1, 0] - Pj[:, 0, 0]) * (Pj[:, 2, 1] - Pj[:, 0, 1]) - (Pj[:, 1, 1] - Pj[:, 0, 1]) * (Pj[:, 2, 0] - Pj[:, 0, 0])
    bad = cr < 0
    S[bad] = S[bad][:, [0, 2, 1]]
    P[bad] = P[bad][:, [0, 2, 1]]
    return idx[S], P


def metric_lengths2(P, gfun):
    """Squared lengths of local edges (F,3) with the metric evaluated at each edge midpoint."""
    out = np.zeros((len(P), 3))
    for p, (a, b) in enumerate(LOCAL_EDGES):
        D = P[:, b] - P[:, a]
        g = gfun(0.5 * (P[:, a] + P[:, b]))  # (F,2,2)
        out[:, p] = np.einsum('fi,fij,fj->f', D, g, D)
    return out


def flip_to_delaunay(cx, gfun, tol=1e-12, maxit=200, verbose=False):
    """Edge flips until every edge satisfies the Delaunay angle condition in metric g. Returns new Complex, #flips."""
    T, P = cx.T.copy(), cx.P.copy()
    nflip = 0
    for _ in range(maxit):
        c = Complex(cx.X, T, P, cx.box)
        l2 = metric_lengths2(P, gfun)
        l = np.sqrt(l2)
        # opposite angle of local edge p is at vertex (p+2)%3: sides l[p] opposite
        ang = np.zeros_like(l)
        for p in range(3):
            a, b2, c2 = l2[:, p], l2[:, (p + 1) % 3], l2[:, (p + 2) % 3]
            ang[:, p] = np.arccos(np.clip((b2 + c2 - a) / (2 * l[:, (p + 1) % 3] * l[:, (p + 2) % 3]), -1, 1))
        tot = np.zeros(c.E)
        np.add.at(tot, c.tri_e.ravel(), ang.ravel())
        bad = np.where(tot > np.pi + tol)[0]
        if verbose:
            print("round", _, len(bad))
        if len(bad) == 0:
            return c, nflip
        # map edge -> its two (tri, local)
        loc = {}
        for f in range(len(T)):
            for p in range(3):
                loc.setdefault(c.tri_e[f, p], []).append((f, p))
        used = set()
        nround = 0
        for e in bad:
            (f1, p1), (f2, p2) = loc[e]
            if f1 in used or f2 in used or f1 == f2:
                continue
            used.update((f1, f2))
            a1, b1 = LOCAL_EDGES[p1]
            ia, ib, ic = T[f1, a1], T[f1, b1], T[f1, (p1 + 2) % 3]
            Pa, Pb, Pc = P[f1, a1].copy(), P[f1, b1].copy(), P[f1, (p1 + 2) % 3].copy()
            # in f2 the shared edge is reversed (b,a) and d opposite
            a2, b2 = LOCAL_EDGES[p2]
            idd = T[f2, (p2 + 2) % 3]
            Qa = (P[f2, b2] if T[f2, b2] == ia else P[f2, a2]).copy()
            Pd = P[f2, (p2 + 2) % 3].copy() + (Pa - Qa)
            # flip only if it strictly improves the angle sum (midpoint-metric lengths are not exactly
            # one flat metric, so both diagonals can exceed pi for near-cocircular quads; never cycle)
            quad = np.array([[Pc, Pa, Pd], [Pc, Pd, Pb]])
            ql2 = metric_lengths2(quad, gfun)
            s_alt = 0.0
            for r in range(2):  # angle opposite local edge (2,0)?? -> new diagonal is edge c-d
                L2 = ql2[r]
                # r=0: tri (c,a,d): edge c-d is local (2,0) -> opposite vertex a (local 1)
                # r=1: tri (c,d,b): edge c-d is local (0,1) -> opposite vertex b (local 2)
                pe = 2 if r == 0 else 0
                a_, b_, c_ = L2[pe], L2[(pe + 1) % 3], L2[(pe + 2) % 3]
                s_alt += np.arccos(np.clip((b_ + c_ - a_) / (2 * np.sqrt(b_ * c_)), -1, 1))
            if not s_alt < tot[e] - tol:
                continue
            T[f1] = (ic, ia, idd)
            P[f1] = (Pc, Pa, Pd)
            T[f2] = (ic, idd, ib)
            P[f2] = (Pc, Pd, Pb)
            nflip += 1
            nround += 1
        if nround == 0:
            return Complex(cx.X, T, P, cx.box), nflip
    raise RuntimeError("flip did not converge")


def local_from_metric(P, gfun):
    """Local triangle shapes in metric g, from midpoint-metric edge lengths."""
    l2 = metric_lengths2(P, gfun)
    l = np.sqrt(l2)
    return embed(l[:, 0], l[:, 2], l[:, 1])  # l01 = edge(0,1), l02 = edge(2,0), l12 = edge(1,2)

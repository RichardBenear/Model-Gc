"""EX-GC196 (exploratory; EX-GC195 gate A): does ONE ordinary massless scalar on a 1+1 random network, rebuilt for each
metric, give the scale of space the known negative term  W[phi]-W[0] = -(1/24 pi) int (d phi)^2 ?   CVM, our construction.
Metric e^{2 phi} delta on a torus, phi = eps cos(2 pi n x/L).  N points at one per unit PROPER area (N fixed).  Everything is
built from geodesic lengths only: intrinsic Delaunay mesh (geodesic edge lengths, flips), cotangent stiffness K,
W = 1/2 ln det'(K)/N = 1/2 ln cofactor.  Exact target for every eps: -pi n^2 eps^2/12 (Liouville action; size drops out).
Control variates (local, covariant, so their own mean shift is only a curvature-squared effect): sum ln K_ii, tr S^2 ... tr S^6."""
import os
for k in ('OMP_NUM_THREADS', 'OPENBLAS_NUM_THREADS', 'MKL_NUM_THREADS'): os.environ[k] = '1'
import numpy as np, scipy.sparse as sp
from scipy.sparse.linalg import splu
from scipy.spatial import Delaunay
from scipy.special import iv
GT, GW = np.polynomial.legendre.leggauss(5); GT, GW = GT / 2, GW / 2                       # s in [-1/2, 1/2]

def length(p, d, eps, k):
    """geodesic length from p to p+d in e^{2 eps cos kx} delta: first-order bent path, error of second order in the bend"""
    L = np.hypot(d[:, 0], d[:, 1]); 
    if eps == 0: return L
    nx, ny = -d[:, 1] / L, d[:, 0] / L; xm = p[:, 0] + .5 * d[:, 0]; grad = lambda s: -eps * k * np.sin(k * (xm + s * d[:, 0])) * nx
    g1 = grad(.5) - grad(-.5); g0 = grad(0.); s = GT[:, None]
    b = L ** 2 * (g0 * (s * s - .25) / 2 + g1 * (s ** 3 - s / 4) / 6); db = L ** 2 * (g0 * s + g1 * (3 * s * s - .25) / 6)
    return (GW[:, None] * np.exp(eps * np.cos(k * (xm + s * d[:, 0] + b * nx))) * np.sqrt(L ** 2 + db ** 2)).sum(0)

def points(u, eps, n):
    """uniform numbers -> points of unit proper density; returns coordinates, box side"""
    N = len(u); B = np.sqrt(N / (iv(0, 2 * eps) if eps else 1.)); x = u[:, 0].copy()
    if eps:                                          # invert the cumulative proper area in x (same map in each of n periods)
        t = np.linspace(0, 1, 4097); j = np.arange(1, 30); F = t + (2 * iv(j, 2 * eps) / iv(0, 2 * eps) * np.sin(2 * np.pi * np.outer(t, j)) / (2 * np.pi * j)).sum(1)
        q = u[:, 0] * n; fl = np.floor(q); x = np.interp(q - fl, F, t)
        for _ in range(3):
            a = 2 * np.pi * np.outer(x, j); f = x + (2 * iv(j, 2 * eps) / iv(0, 2 * eps) * np.sin(a) / (2 * np.pi * j)).sum(1) - (q - fl); x = x - f / (np.exp(2 * eps * np.cos(2 * np.pi * x)) / iv(0, 2 * eps))
        x = (x + fl) / n
    return np.stack([x, u[:, 1]], 1) * B, B

def mesh(P, B):
    """periodic Delaunay in coordinates: triangles (2N,3) of indices and unwrapped positions"""
    N = len(P); f = min(.5, 7 / np.sqrt(N) + .06)
    for w in (f * B, B):                             # a wider margin is needed when a large void touches the edge of the box
        J, X = tiled(P, B, w)
        if len(J) == 2 * N: return J, X
    raise RuntimeError('mesh')

def tiled(P, B, w):
    N = len(P); Q, I = [P], [np.arange(N)]
    for a in (-1, 0, 1):
        for b in (-1, 0, 1):
            if a or b:
                R = P + np.array([a, b]) * B; m = ((R > -w) & (R < B + w)).all(1); Q.append(R[m]); I.append(np.where(m)[0])
    Q, I = np.vstack(Q), np.concatenate(I); T = Delaunay(Q).simplices; J = I[T]; lo = J.argmin(1); keep = T[np.arange(len(T)), lo] < N; T, J = T[keep], J[keep]
    return J, Q[T]

def cots(l):
    """l[t,c] = length opposite corner c -> cot of corner angle"""
    a, b, c = (l ** 2).T; s = .5 * (a + b + c); A4 = np.sqrt(np.maximum(2 * (a * b + b * c + c * a) - a * a - b * b - c * c, 1e-300))
    return np.stack([(b + c - a) / A4, (c + a - b) / A4, (a + b - c) / A4], 1), A4 / 4

def intrinsic(P, B, eps, n, flip=True):
    """flip edges of negative weight.  On a curved surface both diagonals of a nearly cocircular quadrilateral can be slightly
    negative; the diagonal with the larger weight is kept and its weight set to zero (a rule on lengths only)."""
    k = 2 * np.pi * n / B; T, X = mesh(P, B); N = len(P); side = lambda X: np.stack([length(X[:, (c + 1) % 3], X[:, (c + 2) % 3] - X[:, (c + 1) % 3], eps, k) for c in range(3)], 1)
    l = side(X); nf = 0
    for it in range(200):
        C, A = cots(l); i, j = T[:, [1, 2, 0]].ravel(), T[:, [2, 0, 1]].ravel(); key = np.minimum(i, j) * N + np.maximum(i, j); o = np.argsort(key, kind='stable'); ks = key[o]
        if (ks[::2] != ks[1::2]).any() or (ks[::2][1:] == ks[1::2][:-1]).any(): raise RuntimeError('pairing')
        w = .5 * (C.ravel()[o[::2]] + C.ravel()[o[1::2]]); bad = np.where(w < -1e-12)[0] if flip else np.zeros(0, int); go = []
        if len(bad):
            t1, c1 = np.divmod(o[2 * bad], 3); t2, c2 = np.divmod(o[2 * bad + 1], 3); p, q = (c1 + 1) % 3, (c1 + 2) % 3; c2p = (T[t2] == T[t1, p][:, None]).argmax(1)
            xa, xp, xq = X[t1, c1], X[t1, p], X[t1, q]; xb = X[t2, c2] - X[t2, c2p] + xp; tri = lambda a, b, c: np.stack([a, b, c], 1)
            n1, n2 = tri(xa, xp, xb), tri(xa, xb, xq); l1, l2 = side(n1), side(n2); wn = .5 * (cots(l1)[0][:, 1] + cots(l2)[0][:, 2]); used = set()
            for e in np.argsort(w[bad]):
                if wn[e] > w[bad[e]] and t1[e] not in used and t2[e] not in used: used |= {t1[e], t2[e]}; go.append(e)
        if not len(go): return ks[::2] // N, ks[::2] % N, np.maximum(w, 0) if flip else w, A, T, nf, float(-w[w < 0].sum())
        go = np.array(go); ia, ip, iq, ib = T[t1[go], c1[go]], T[t1[go], p[go]], T[t1[go], q[go]], T[t2[go], c2[go]]
        if (ia == ib).any(): raise RuntimeError('degenerate')
        T[t1[go]], X[t1[go]], l[t1[go]] = np.stack([ia, ip, ib], 1), n1[go], l1[go]; T[t2[go]], X[t2[go]], l[t2[go]] = np.stack([ia, ib, iq], 1), n2[go], l2[go]; nf += len(go)
    raise RuntimeError('flips')

def observables(P, B, eps, n, m2=None, flip=True):
    i, j, w, A, T, nf, neg = intrinsic(P, B, eps, n, flip); N = len(P); W = sp.csr_matrix((np.r_[w, w], (np.r_[i, j], np.r_[j, i])), shape=(N, N)); d = np.asarray(W.sum(1)).ravel()
    K = (sp.diags(d) - W).tocsc(); opt = dict(permc_spec='MMD_AT_PLUS_A', diag_pivot_thresh=0., options=dict(SymmetricMode=True)); lu = splu(K[1:, 1:], **opt); full = .5 * np.log(np.abs(lu.U.diagonal())).sum()
    r = sp.diags(d ** -.5); S = (r @ W @ r).tocsr(); S2 = S @ S; S3 = S2 @ S; dot = lambda X, Y: X.multiply(Y).sum()
    out = [full, .5 * np.log(d).sum(), dot(S, S), dot(S2, S), dot(S2, S2), dot(S3, S2), dot(S3, S3)]
    if m2: vol = np.bincount(T.ravel(), np.repeat(A / 3, 3), N); out.append(.5 * np.log(np.abs(splu((K + m2 * sp.diags(vol)).tocsc(), **opt).U.diagonal())).sum())
    return np.array(out), nf, A.sum(), neg

"""EX-GC133 Stage E engine: Hodge Dirac-Kahler vacuum (all form degrees) on a periodic simplicial complex in any
dimension d (used for d = 4; d = 3 reproduces exgc133b).  CVM, our construction.
Elements are keyed by (sorted vertex ids, displacements from the lowest-id vertex); every simplex is stored in
id-sorted vertex order, so all local sub-faces are canonically oriented (sign +1).
Stars: 1 per vertex (count), Whitney k-form Galerkin mass for 1 <= k <= d-1, 1/volume for top simplices.
W(m) = -sum_k logdet(Delta_k + m^2) = -(2 sum_{k<d} S_k + 2^d ln m^2),  S_k = coexact part of degree k.
"""
import os
for _k in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS"): os.environ[_k] = "1"
import itertools, math
import numpy as np, scipy.sparse as sp, scipy.sparse.linalg as sl
from scipy.spatial import Delaunay
from scipy.linalg import expm


def poisson_u(L, d, rng): return rng.random((rng.poisson(L ** d), d))


def grid_u(L, d):
    g = (np.arange(L) + 0.5) / L
    return np.array(np.meshgrid(*([g] * d), indexing="ij")).reshape(d, -1).T


def delaunay(U, B, margin):
    N, d = U.shape; sh = np.array(list(itertools.product((-1, 0, 1), repeat=d)), float)
    Ut = (U[None] + sh[:, None]).reshape(-1, d); idx = np.tile(np.arange(N), len(sh))
    keep = np.all((Ut > -margin) & (Ut < 1 + margin), axis=1); Ut, idx = Ut[keep], idx[keep]
    S = Delaunay(Ut @ B.T, qhull_options="Qbb Qc Qz Q12 Qt").simplices
    cen = Ut[S].mean(1); k = np.all((cen >= 0) & (cen < 1), axis=1); S = S[k]
    return idx[S], Ut[S]


def kuhn(L, d):
    T, P = [], []
    for base in itertools.product(range(L), repeat=d):
        base = np.array(base)
        for pm in itertools.permutations(range(d)):
            v = [base.copy()]
            for a in pm:
                n = v[-1].copy(); n[a] += 1; v.append(n)
            ids = [int(np.ravel_multi_index(tuple(x % L), (L,) * d)) for x in v]
            T.append(ids); P.append([(x + 0.5) / L for x in v])
    return np.array(T), np.array(P)


class Cx:
    def __init__(self, N, T, Pu, U=None):
        d = T.shape[1] - 1; self.d, self.N = d, N
        o = np.argsort(T, axis=1, kind="stable"); T = np.take_along_axis(T, o, 1); Pu = np.take_along_axis(Pu, o[:, :, None], 1)
        self.T, self.Pu = T, Pu
        self.sub = {k: list(itertools.combinations(range(d + 1), k + 1)) for k in range(d + 1)}
        keys = {k: {} for k in range(1, d + 1)}; self.loc = {}
        off = np.rint(Pu - U[T]).astype(np.int64)          # integer periodic image of each vertex (exact keys)
        for k in range(1, d):
            ids = np.zeros((len(T), len(self.sub[k])), int); D = keys[k]
            for p, s in enumerate(self.sub[k]):
                s = list(s); I = T[:, s]; R = off[:, s]; Rel = (R[:, 1:] - R[:, :1]).reshape(len(T), -1)
                for t in range(len(T)):
                    kk = (tuple(I[t]), tuple(Rel[t]))
                    g = D.get(kk)
                    if g is None: g = D[kk] = len(D)
                    ids[t, p] = g
            self.loc[k] = ids
        self.loc[0] = T.copy(); self.loc[d] = np.arange(len(T))[:, None]
        self.n = [N] + [len(keys[k]) for k in range(1, d)] + [len(T)]
        # incidence d_k: (k+1)-faces -> k-faces, from the simplices' local structure (canonical order => sign (-1)^i)
        self.dk = []
        for k in range(d):
            r, c, v = [], [], []
            for p, s in enumerate(self.sub[k + 1]):
                for i in range(k + 2):
                    f = s[:i] + s[i + 1:]; q = self.sub[k].index(f)
                    r.append(self.loc[k + 1][:, p]); c.append(self.loc[k][:, q]); v.append(np.full(len(T), (-1.0) ** i))
            r, c, v = np.concatenate(r), np.concatenate(c), np.concatenate(v)
            M = sp.coo_matrix((v, (r, c)), shape=(self.n[k + 1], self.n[k])).tocsr()
            M.data = np.sign(M.data); M.eliminate_zeros(); self.dk.append(M)   # duplicates from shared faces -> same sign


def whitney(cx, B):
    d = cx.d; X = cx.Pu @ B.T; J = np.swapaxes(X[:, 1:] - X[:, :1], 1, 2)
    vol = np.abs(np.linalg.det(J)) / math.factorial(d); Ji = np.linalg.inv(J)
    G = np.concatenate([-Ji.sum(1, keepdims=True), Ji], axis=1); Gm = np.einsum("tad,tbd->tab", G, G)
    I = (np.ones((d + 1, d + 1)) + np.eye(d + 1)) / ((d + 1) * (d + 2))
    Ms = [sp.identity(cx.N, format="csr")]
    for k in range(1, d):
        F = cx.sub[k]; nf = len(F); Ml = np.zeros((len(X), nf, nf)); f2 = math.factorial(k) ** 2
        for p, s in enumerate(F):
            for q, t in enumerate(F):
                acc = 0.0
                for i in range(k + 1):
                    si = s[:i] + s[i + 1:]
                    for j in range(k + 1):
                        tj = t[:j] + t[j + 1:]
                        sub = Gm[:, list(si)][:, :, list(tj)]
                        acc = acc + ((-1) ** (i + j)) * I[s[i], t[j]] * np.linalg.det(sub)
                Ml[:, p, q] = f2 * vol * acc
        L = cx.loc[k]; Ms.append(sp.csr_matrix((Ml.ravel(), (np.repeat(L, nf, 1).ravel(), np.tile(L, (1, nf)).ravel())), shape=(cx.n[k], cx.n[k])))
    Ms.append(sp.diags(1.0 / vol).tocsr())
    return Ms, vol


try:
    from sksparse.cholmod import cholesky as _chol
except Exception:
    _chol = None


def logdet_spd(A):
    if _chol is not None:
        R = _chol(sp.csc_matrix(A))[0]; return 2.0 * float(np.sum(np.log(R.diagonal())))
    lu = sl.splu(sp.csc_matrix(A), permc_spec="MMD_AT_PLUS_A", options=dict(SymmetricMode=True))
    return float(np.sum(np.log(np.abs(lu.U.diagonal()))))


def ranks(n, d):
    h = [math.comb(d, k) for k in range(d + 1)]; r = []
    prev = 0
    for k in range(d):
        rk = n[k] - h[k] - prev; r.append(rk); prev = rk
    return r


def W_fast(cx, Ms, masses):
    d = cx.d; r = ranks(cx.n, d); A = [cx.dk[k].T @ Ms[k + 1] @ cx.dk[k] for k in range(d)]
    lM = [0.0] + [logdet_spd(Ms[k]) for k in range(1, d)]; out = {}
    for m in masses:
        l2 = np.log(m * m); S = 0.0
        for k in range(d):
            S += logdet_spd(A[k] + m * m * Ms[k]) - lM[k] - (cx.n[k] - r[k]) * l2
        out[m] = -(2 * S + 2 ** d * l2)
    return out


def W_block(cx, Ms, masses):
    """Independent route: full block matrix H = M(D) + m M Gamma, LU."""
    d = cx.d; out = {}; ldM = sum(logdet_spd(M) for M in Ms)
    for m in masses:
        blk = [[None] * (d + 1) for _ in range(d + 1)]
        for k in range(d + 1): blk[k][k] = ((-1) ** k) * m * Ms[k]
        for k in range(d):
            Bk = Ms[k + 1] @ cx.dk[k]; blk[k + 1][k] = Bk; blk[k][k + 1] = Bk.T
        H = sp.bmat(blk, format="csc"); lu = sl.splu(H, permc_spec="COLAMD")
        out[m] = -2.0 * (float(np.sum(np.log(np.abs(lu.U.diagonal())))) - ldM)
    return out


def strain(eps, ch, d):
    S = np.zeros((d, d))
    if ch == "diag": S[0, 0], S[1, 1] = 1, -1
    else: S[0, 1] = S[1, 0] = 1
    return expm(eps * S / np.sqrt(2))


def complex_for(sub, U, L, B):
    d = U.shape[1]
    if sub == "R": T, Pu = kuhn(L, d); return Cx(len(U), T, Pu, U)
    T, Pu = delaunay(U, B, 3.0 / L); return Cx(len(U), T, Pu, U)

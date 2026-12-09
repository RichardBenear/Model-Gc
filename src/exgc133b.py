"""EX-GC133 Stage B engine (exploratory): 3D (2+1D Euclidean) Hodge Dirac-Kahler vacuum on a periodic tetrahedral
complex, all form degrees, uniform traceless strain of the torus.  CVM, our construction.

Complex: points in fractional coords u in [0,1)^3, box matrix B (columns = lattice vectors), positions B u.
  Poisson substrate: Delaunay of the 27 periodic copies (intrinsic: Delaunay in the strained metric = Delaunay of B u).
  Regular substrate: cubic grid, Freudenthal (Kuhn) 6 tets per cube, connectivity fixed (labelled).
Hodge stars: M0 = 1 per vertex (count), M1/M2 Whitney (Galerkin), M3 = 1/volume (Whitney).
W(m) = -sum_k logdet(Delta_k + m^2) = -2 [logdet|H| - sum_k logdet M_k],  H = M (d + d^dag) + m M Gamma
  (block symmetric; Gamma = +1 even / -1 odd degrees; (D + m Gamma)^2 = Delta + m^2).
"""
import os
for _k in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS"): os.environ[_k] = "1"
import numpy as np, scipy.sparse as sp, scipy.sparse.linalg as sl
from scipy.spatial import Delaunay
from scipy.linalg import expm

LE = ((0, 1), (0, 2), (0, 3), (1, 2), (1, 3), (2, 3))
LF = ((1, 2, 3), (0, 2, 3), (0, 1, 3), (0, 1, 2))     # face opposite vertex i is LF[i]


def perm_parity(a):
    a = list(a); s = 1
    for i in range(len(a)):
        for j in range(i + 1, len(a)):
            if a[i] > a[j]: s = -s
    return s


def poisson_u(L, rng):
    n = rng.poisson(L ** 3); return rng.random((n, 3))


def grid_u(L):
    g = (np.arange(L) + 0.5) / L
    return np.array(np.meshgrid(g, g, g, indexing="ij")).reshape(3, -1).T


def delaunay_tets(U, B):
    """Periodic Delaunay in the metric of box B: (T,4) vertex ids, (T,4,3) unwrapped positions."""
    N = len(U); sh = np.array([(i, j, k) for i in (-1, 0, 1) for j in (-1, 0, 1) for k in (-1, 0, 1)], float)
    Ut = (U[None] + sh[:, None]).reshape(-1, 3); idx = np.tile(np.arange(N), 27)
    Xt = Ut @ B.T
    S = Delaunay(Xt, qhull_options="Qbb Qc Qz Q12 Qt").simplices
    cen = Ut[S].mean(1); keep = np.all((cen >= 0) & (cen < 1), axis=1); S = S[keep]
    return idx[S], Ut[S]


def freudenthal_tets(L):
    """Kuhn triangulation of the L^3 grid: 6 tets per cube along the (1,1,1) diagonal; fractional unwrapped coords."""
    import itertools
    T, P = [], []
    h = 1.0 / L
    for i, j, k in itertools.product(range(L), repeat=3):
        base = np.array([i, j, k])
        for pm in itertools.permutations(range(3)):
            v = [base.copy()]
            for a in pm:
                n = v[-1].copy(); n[a] += 1; v.append(n)
            ids = [((x % L) * L + (y % L)) * L + (z % L) for x, y, z in v]
            T.append(ids); P.append([(np.array(x) + 0.5) * h for x in v])
    return np.array(T), np.array(P)


class Cx:
    """Periodic tetrahedral complex: incidence d0 (E,V), d1 (F,E), d2 (T,F) and local-to-global maps."""
    def __init__(self, N, T, Pu):
        self.N = N; self.T = T.copy(); self.Pu = Pu.copy()
        # orientation fixed later in geometry (sign of volume in metric B); here only build combinatorics
        def key(ids, pts):
            o = np.argsort(ids, kind="stable"); ids = ids[o]; pts = pts[o]
            d = np.round(pts[1:] - pts[0], 6)
            return (tuple(ids.tolist()), tuple(d.ravel().tolist())), o
        ekey, fkey = {}, {}
        te = np.zeros((len(T), 6), int); tes = np.zeros((len(T), 6)); tf = np.zeros((len(T), 4), int); tfs = np.zeros((len(T), 4))
        eids, fids = [], []
        for t in range(len(T)):
            for p, (a, b) in enumerate(LE):
                kk, o = key(T[t, [a, b]], Pu[t, [a, b]])
                if kk not in ekey: ekey[kk] = len(eids); eids.append(kk[0])
                te[t, p] = ekey[kk]; tes[t, p] = 1 if o[0] == 0 else -1
            for p, fv in enumerate(LF):
                kk, o = key(T[t, list(fv)], Pu[t, list(fv)])
                if kk not in fkey: fkey[kk] = len(fids); fids.append(kk[0])
                tf[t, p] = fkey[kk]; tfs[t, p] = perm_parity(o)
        self.E, self.F, self.Tn = len(eids), len(fids), len(T)
        self.te, self.tes, self.tf, self.tfs = te, tes, tf, tfs
        E = np.array(eids)
        self.d0 = sp.csr_matrix((np.r_[-np.ones(self.E), np.ones(self.E)], (np.r_[np.arange(self.E), np.arange(self.E)], np.r_[E[:, 0], E[:, 1]])), shape=(self.E, N))
        # d1 from local tet faces: face (i,j,k) local -> boundary e_jk - e_ik + e_ij (in local orientation)
        r, c, v = [], [], []
        seen = set()
        for t in range(len(T)):
            for p, fv in enumerate(LF):
                f = tf[t, p]
                if f in seen: continue
                seen.add(f)
                s = tfs[t, p]
                i, j, k = fv
                for (a, b), sg in (((j, k), 1), ((i, k), -1), ((i, j), 1)):
                    q = LE.index((a, b)); r.append(f); c.append(te[t, q]); v.append(s * sg * tes[t, q])
        self.d1 = sp.csr_matrix((v, (r, c)), shape=(self.F, self.E))
        r, c, v = [], [], []
        for t in range(len(T)):
            for p in range(4):
                r.append(t); c.append(tf[t, p]); v.append(((-1) ** p) * tfs[t, p])
        self.d2_local = (np.array(r), np.array(c), np.array(v, float))

    def d2(self, tsign):
        r, c, v = self.d2_local
        return sp.csr_matrix((v * tsign[r], (r, c)), shape=(self.Tn, self.F))


def local_whitney(X):
    """X (T,4,3) positions (any orientation). Returns vol (signed), M1 (T,6,6), M2 (T,4,4) in local orientation."""
    J = np.stack([X[:, 1] - X[:, 0], X[:, 2] - X[:, 0], X[:, 3] - X[:, 0]], axis=2)
    vol = np.linalg.det(J) / 6.0
    Ji = np.linalg.inv(J)                         # rows = grad lambda_1..3
    G = np.concatenate([-Ji.sum(1, keepdims=True), Ji], axis=1)   # (T,4,3)
    av = np.abs(vol)
    I = (np.ones((4, 4)) + np.eye(4)) / 20.0
    Gm = np.einsum("tad,tbd->tab", G, G)
    M1 = np.zeros((len(X), 6, 6))
    for p, (a, b) in enumerate(LE):
        for q, (c, d) in enumerate(LE):
            M1[:, p, q] = av * (I[a, c] * Gm[:, b, d] - I[a, d] * Gm[:, b, c] - I[b, c] * Gm[:, a, d] + I[b, d] * Gm[:, a, c])
    # 2-forms: w_abc = 2 (l_a g_b x g_c + l_b g_c x g_a + l_c g_a x g_b)
    terms = []
    for (a, b, c) in LF:
        terms.append([(a, np.cross(G[:, b], G[:, c])), (b, np.cross(G[:, c], G[:, a])), (c, np.cross(G[:, a], G[:, b]))])
    M2 = np.zeros((len(X), 4, 4))
    for p in range(4):
        for q in range(4):
            s = 0
            for (x, Cx_) in terms[p]:
                for (y, Cy) in terms[q]:
                    s = s + I[x, y] * np.einsum("td,td->t", Cx_, Cy)
            M2[:, p, q] = 4 * av * s
    return vol, M1, M2


def operators(cx, B):
    X = cx.Pu @ B.T
    vol, M1l, M2l = local_whitney(X)
    ts = np.sign(vol)                     # tet orientation relative to local order
    av = np.abs(vol)
    S1 = cx.tes[:, :, None] * cx.tes[:, None, :]
    M1 = sp.csr_matrix(((M1l * S1).ravel(), (np.repeat(cx.te, 6, 1).ravel(), np.tile(cx.te, (1, 6)).ravel())), shape=(cx.E, cx.E))
    S2 = cx.tfs[:, :, None] * cx.tfs[:, None, :]
    M2 = sp.csr_matrix(((M2l * S2).ravel(), (np.repeat(cx.tf, 4, 1).ravel(), np.tile(cx.tf, (1, 4)).ravel())), shape=(cx.F, cx.F))
    M3 = sp.diags(1.0 / av)
    M0 = sp.identity(cx.N, format="csr")
    return [M0, M1, M2, M3], [cx.d0, cx.d1, cx.d2(ts)], av


def logdet_abs(A, spec="COLAMD"):
    lu = sl.splu(sp.csc_matrix(A), permc_spec=spec)
    return float(np.sum(np.log(np.abs(lu.U.diagonal()))))


def logdet_spd(A):
    lu = sl.splu(sp.csc_matrix(A), permc_spec="MMD_AT_PLUS_A", options=dict(SymmetricMode=True))
    return float(np.sum(np.log(np.abs(lu.U.diagonal()))))


def H_of(Ms, ds, m):
    M0, M1, M2, M3 = Ms; d0, d1, d2 = ds
    B01 = M1 @ d0; B12 = M2 @ d1; B23 = M3 @ d2
    return sp.bmat([[m * M0, B01.T, None, None],
                    [B01, -m * M1, B12.T, None],
                    [None, B12, m * M2, B23.T],
                    [None, None, B23, -m * M3]], format="csc")


def W_many(Ms, ds, masses):
    """W(m) = -sum_k logdet(Delta_k + m^2) for each mass."""
    ldM = sum(logdet_spd(M) for M in Ms)
    return {m: -2.0 * (logdet_abs(H_of(Ms, ds, m)) - ldM) for m in masses}


def strain(eps, ch):
    S = dict(diag=np.diag([1.0, -1.0, 0.0]), off=np.array([[0, 1.0, 0], [1.0, 0, 0], [0, 0, 0]]))[ch] / np.sqrt(2)
    return expm(eps * S)


def complex_for(sub, U, L, B):
    if sub == "R":
        T, Pu = freudenthal_tets(L); return Cx(len(U), T, Pu)
    T, Pu = delaunay_tets(U, B); return Cx(len(U), T, Pu)


def W_fast(Ms, ds, masses):
    """Same W via SPD pieces (Hodge): sum_k ld(Delta_k+m^2) = 2 ld0 + 2 ld3 + 2 s1c + 4 ln m^2,
    ld0 = ld(d0'M1 d0 + m^2), s1c = ld(d1'M2 d1 + m^2 M1) - ld M1 - (V+2) ln m^2,
    ld3 = T ln m^2 + ld(M2 + d2'M3 d2/m^2) - ld M2."""
    M0, M1, M2, M3 = Ms; d0, d1, d2 = ds; V = M0.shape[0]; T = M3.shape[0]
    K0 = d0.T @ M1 @ d0; A1 = d1.T @ M2 @ d1; A3 = d2.T @ M3 @ d2
    lM1, lM2 = logdet_spd(M1), logdet_spd(M2); out = {}
    for m in masses:
        l2 = np.log(m * m)
        ld0 = logdet_spd(K0 + m * m * M0)
        s1c = logdet_spd(A1 + m * m * M1) - lM1 - (V + 2) * l2
        ld3 = T * l2 + logdet_spd(M2 + A3 / (m * m)) - lM2
        out[m] = -(2 * ld0 + 2 * ld3 + 2 * s1c + 4 * l2)
    return out

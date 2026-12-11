"""EX-GC137 engine: Wilson-Dirac spinors on the vertices of a 4D periodic simplicial complex (random Poisson-Delaunay
or labelled Kuhn grid).  CVM, our construction.  Design: spec/EX-GC137_design.md.

Weights (any d): |*e_ij| = l_ij * w_ij, w_ij = -sum_T |T| grad(lambda_i).grad(lambda_j)   (P1 stiffness = circumcentric
dual ratio); vertex volume V_i = sum_j l_ij |*e_ij| / (2d).  Identity used as a check: sum_j |*e| l n n^T = 2 V_i I.
Operator (unnormalised):  K = sum_edges (|*e|/2) [ gamma.n^(i) U_ij  (i<-j)  +  r (1 - U_ij) ]  + m diag(V)  (x 1_4)
so that V^-1 K = D_W + m.  Euclidean Hermitian gammas.  Spin transport: global frames (flat) or random vertex frames
(R_i in SO(4), S_i in Spin(4) = diag(A_i, B_i)); vertex lifts U_ij = S_i^-1 S_j (exact gauge copy).  Spin structure:
antiperiodic (AP) in all directions via edge signs (-1)^(sum of periodic offsets).
"""
import os
for _k in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS"): os.environ[_k] = "1"
import itertools, math
import numpy as np, scipy.sparse as sp, scipy.sparse.linalg as sl
from scipy.spatial import Delaunay
from scipy.special import kv

s1 = np.array([[0, 1], [1, 0]], complex); s2 = np.array([[0, -1j], [1j, 0]]); s3 = np.array([[1, 0], [0, -1]], complex)
Z2 = np.zeros((2, 2)); I2 = np.eye(2)
GAM = [np.block([[Z2, -1j * s], [1j * s, Z2]]) for s in (s1, s2, s3)] + [np.block([[Z2, I2], [I2, Z2]]).astype(complex)]
GAM = np.array(GAM)                                    # (4,4,4): Hermitian, {g_mu, g_nu} = 2 delta


def gdot(n): return np.tensordot(n, GAM, axes=(0, 0))


def kuhn(L, d=4):
    T, P = [], []
    for base in itertools.product(range(L), repeat=d):
        base = np.array(base)
        for pm in itertools.permutations(range(d)):
            v = [base.copy()]
            for a in pm:
                q = v[-1].copy(); q[a] += 1; v.append(q)
            T.append([int(np.ravel_multi_index(tuple(x % L), (L,) * d)) for x in v]); P.append([(x + 0.5) / L for x in v])
    return np.array(T), np.array(P)


def grid_u(L, d=4):
    g = (np.arange(L) + 0.5) / L
    return np.array(np.meshgrid(*([g] * d), indexing="ij")).reshape(d, -1).T


def delaunay(U, B, margin):
    N, d = U.shape; sh = np.array(list(itertools.product((-1, 0, 1), repeat=d)), float)
    Ut = (U[None] + sh[:, None]).reshape(-1, d); idx = np.tile(np.arange(N), len(sh))
    keep = np.all((Ut > -margin) & (Ut < 1 + margin), axis=1); Ut, idx = Ut[keep], idx[keep]
    S = Delaunay(Ut @ B.T, qhull_options="Qbb Qc Qz Q12 Qt").simplices
    cen = Ut[S].mean(1); k = np.all((cen >= 0) & (cen < 1), axis=1); S = S[k]
    return idx[S], Ut[S]


def rand_spin(rng):
    """Random Spin(4) element S = diag(A, B), A, B in SU(2), and its SO(4) image R with S^-1 g_mu S = sum_nu R[mu,nu] g_nu."""
    def su2():
        q = rng.normal(size=4); q /= np.linalg.norm(q)
        return q[0] * I2 + 1j * (q[1] * s1 + q[2] * s2 + q[3] * s3)
    S = np.block([[su2(), Z2], [Z2, su2()]]); Si = S.conj().T
    R = np.array([[np.trace(Si @ GAM[m] @ S @ GAM[n]).real / 4 for n in range(4)] for m in range(4)])
    return S, R


class Complex4:
    """u: fractional points (N,4); B: torus basis (rows of positions = u @ B.T); tris: optional fixed (T, P)."""

    def __init__(self, u, B, tris=None, margin=None, spin=(-1, -1, -1, -1), grid=None):
        self.N = N = len(u); d = 4; B = np.asarray(B, float); self.B = B
        if grid is not None:                                  # labelled hypercubic grid (B diagonal): Voronoi = boxes
            self._grid(u, B, grid, spin); return
        if tris is None:
            Lmin = np.linalg.svd(B, compute_uv=False).min()
            T, P = delaunay(u, B, (3.5 if margin is None else margin) / Lmin)
        else:
            T, P = tris
        X = P @ B.T; J = np.swapaxes(X[:, 1:] - X[:, :1], 1, 2); vol = np.abs(np.linalg.det(J)) / math.factorial(d)
        self.vol_total = float(vol.sum()); self.nsimp = len(T)
        # circumcentres (metric coordinates, in the frame of each simplex's own unwrapped copy)
        A = 2 * (X[:, 1:] - X[:, :1]); bb = (X[:, 1:] ** 2).sum(2) - (X[:, :1] ** 2).sum(2); cc = np.linalg.solve(A, bb[..., None])[..., 0]
        off = np.rint(P - u[T]).astype(np.int64)
        pa, pb = np.array(list(itertools.combinations(range(d + 1), 2))).T
        I = T[:, pa]; Jv = T[:, pb]; O = off[:, pb] - off[:, pa]; sw = I > Jv
        I2, J2 = np.where(sw, Jv, I), np.where(sw, I, Jv); O2 = np.where(sw[..., None], -O, O)
        # circumcentre relative to vertex i's unwrapped position (so it is image-independent)
        xi = np.where(sw[..., None], X[:, pb], X[:, pa]); rel = cc[:, None, :] - xi
        key = np.concatenate([I2.reshape(-1, 1), J2.reshape(-1, 1), O2.reshape(-1, d)], axis=1)
        uk, inv = np.unique(key, axis=0, return_inverse=True); inv = inv.ravel(); rel = rel.reshape(-1, d)
        self.i, self.j, self.off = uk[:, 0], uk[:, 1], uk[:, 2:]; E = len(uk)
        dx = (u[self.j] + self.off - u[self.i]) @ B.T; self.l = np.linalg.norm(dx, axis=1); self.t = dx / self.l[:, None]
        # Voronoi facet of edge e = convex hull of the circumcentres of its simplices, in the bisector hyperplane
        order = np.argsort(inv, kind='stable'); starts = np.searchsorted(inv[order], np.arange(E + 1))
        from scipy.spatial import ConvexHull
        star = np.zeros(E)
        for e in range(E):
            Q = rel[order[starts[e]:starts[e + 1]]]; tvec = self.t[e]
            Bp = np.linalg.svd(np.eye(d) - np.outer(tvec, tvec))[0][:, :d - 1]
            q = Q @ Bp
            try: star[e] = ConvexHull(q).volume
            except Exception: star[e] = 0.0
        self.star = star; self.w = star / self.l; self.nstar = starts[1:] - starts[:-1]
        self.V = np.zeros(N); np.add.at(self.V, self.i, self.l * self.star / (2 * d)); np.add.at(self.V, self.j, self.l * self.star / (2 * d))
        self.sgn = np.prod(np.where(self.off % 2 == 1, np.array(spin)[None, :], 1), axis=1).astype(float)
        self.neg = float(np.mean(self.star <= 1e-12)); self.d = d

    def _grid(self, u, B, L, spin):
        d = 4; a = np.diag(B) / L; idx = np.arange(L ** d).reshape((L,) * d); I, J, O = [], [], []
        for mu in range(d):
            jj = np.roll(idx, -1, axis=mu); o = np.zeros((L,) * d + (d,), int); sl_ = [slice(None)] * d; sl_[mu] = L - 1
            o[tuple(sl_) + (mu,)] = 1
            I.append(idx.ravel()); J.append(jj.ravel()); O.append(o.reshape(-1, d))
        I, J, O = np.concatenate(I), np.concatenate(J), np.concatenate(O)
        self.i, self.j, self.off = I, J, O
        dx = (u[J] + O - u[I]) @ B.T; self.l = np.linalg.norm(dx, axis=1); self.t = dx / self.l[:, None]
        mu = np.argmax(np.abs(self.t), axis=1); self.star = np.prod(a) / a[mu]; self.w = self.star / self.l
        self.V = np.full(self.N, np.prod(a)); self.vol_total = float(self.V.sum()); self.nsimp = 0; self.nstar = None
        self.sgn = np.prod(np.where(self.off % 2 == 1, np.array(spin)[None, :], 1), axis=1).astype(float); self.neg = 0.0; self.d = d

    def voronoi_identity(self):
        """max |sum_j |*e| l n n^T / (2 V_i) - I| over vertices (exact for Delaunay-Voronoi)."""
        M = np.zeros((self.N, 4, 4)); c = self.star * self.l
        o = np.einsum('e,ea,eb->eab', c, self.t, self.t); np.add.at(M, self.i, o); np.add.at(M, self.j, o)
        return float(np.abs(M / (2 * self.V[:, None, None]) - np.eye(4)).max())

    def operator(self, m, r=1.0, frames=None):
        """Sparse K (4N x 4N complex).  frames: None (global) or (S, R) arrays (N,4,4) from rand_spin per vertex."""
        i, j, t, sg = self.i, self.j, self.t, self.sgn; h = 0.5 * self.star; E = len(i)
        if frames is None:
            Uij = sg[:, None, None] * np.eye(4)[None]; ni, nj = t, -t
        else:
            S, R = frames; Uij = sg[:, None, None] * np.einsum('eba,ebc->eac', S[i].conj(), S[j])
            ni = np.einsum('eba,eb->ea', R[i], t); nj = np.einsum('eba,eb->ea', R[j], -t)
        Uji = np.conj(np.swapaxes(Uij, 1, 2))
        gi = np.einsum('ea,abc->ebc', ni, GAM); gj = np.einsum('ea,abc->ebc', nj, GAM)
        Bij = h[:, None, None] * (gi @ Uij - r * Uij); Bji = h[:, None, None] * (gj @ Uji - r * Uji)
        a4 = np.arange(4)
        def idx(a, b):
            rr = (4 * a)[:, None, None] + a4[None, :, None] + 0 * a4[None, None, :]
            cc = (4 * b)[:, None, None] + 0 * a4[None, :, None] + a4[None, None, :]
            return rr.ravel(), cc.ravel()
        r1, c1 = idx(i, j); r2, c2 = idx(j, i)
        diag = np.zeros(self.N); np.add.at(diag, i, r * h); np.add.at(diag, j, r * h)
        dg = np.repeat(diag + m * self.V, 4).astype(complex)
        rows = np.concatenate([r1, r2, np.arange(4 * self.N)]); cols = np.concatenate([c1, c2, np.arange(4 * self.N)])
        vals = np.concatenate([Bij.ravel(), Bji.ravel(), dg])
        return sp.coo_matrix((vals, (rows, cols)), shape=(4 * self.N, 4 * self.N)).tocsc()

    def hop_part(self, frames=None):
        return self.operator(0.0, r=0.0, frames=frames)


def logdet(K):
    lu = sl.splu(K, permc_spec="COLAMD")
    return float(np.sum(np.log(np.abs(lu.U.diagonal()))))


def logdet_dense(K):
    return float(np.linalg.slogdet(K.toarray())[1])


# ---------------- continuum: finite-size (image-sum) part of ln det(D + m), 4D, AP spinors ----------------
def cont_F(B, m, R=14):
    """F = -(2V/16 pi^2) sum_{w!=0} chi(w) * I(a),  a = |Bw|^2/4,  I = int t^-3 e^{-a/t - m^2 t} dt
       = 2 (m^2/a) K_2(2 m sqrt a)  (m > 0),  1/a^2 (m = 0).   chi = (-1)^(sum w)."""
    B = np.asarray(B, float); V = abs(np.linalg.det(B)); rng_ = np.arange(-R, R + 1)
    W = np.array(np.meshgrid(*([rng_] * 4), indexing='ij')).reshape(4, -1).T
    W = W[np.any(W != 0, axis=1)]; chi = (-1.0) ** (W.sum(1) % 2); a = np.sum((W @ B.T) ** 2, axis=1) / 4
    if m == 0: I = 1 / a ** 2
    else: I = 2 * (m * m / a) * kv(2, 2 * m * np.sqrt(a))
    return float(-2 * V / (16 * np.pi ** 2) * np.sum(chi * I))


def grid_fourier(L, e, m, r=1.0):
    """Exact ln|det K| of the labelled AP grid (same normalisation as Complex4(grid=L)): K(k) = sum_mu h_mu [2i g_mu sin k_mu
    + 2r(1 - cos k_mu)] + m V,  h_mu = prod(a)/(2 a_mu);  det_4x4 = (A^2 + |b|^2)^2."""
    a = np.diag(strainB(L, e)) / L; V = np.prod(a); h = V / (2 * a); k = np.pi * (2 * np.arange(L) + 1) / L
    K = np.meshgrid(*([k] * 4), indexing='ij')
    A = m * V + sum(2 * r * h[mu] * (1 - np.cos(K[mu])) for mu in range(4)); b2 = sum((2 * h[mu] * np.sin(K[mu])) ** 2 for mu in range(4))
    return float(2 * np.sum(np.log(A * A + b2)))


def strainB(L, e): return L * np.diag([np.exp(e), np.exp(-e), 1.0, 1.0])

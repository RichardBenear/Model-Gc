"""EX-GC137 Stage B engine: Wilson-Dirac spinors on 4D random points in a CURVED metric g(x) on the box torus
[0,L)^4 (coordinates X).  CVM, our construction.  Plan: spec/EX-GC137B_plan.md.

Construction (intrinsic to the order that matters):
- Points: Poisson with density sqrt(g) (rejection sampling).
- Per vertex i: neighbours within a coordinate radius, mapped by the symmetric vierbein E_i = sqrt(g(X_i)), so the
  metric is flat there; local Delaunay + Voronoi star of i (facet volume = hull of circumcentres in the bisector).
- Edge weight |*e| and length l = average of the i-side and j-side values (midpoint metric up to O(eps (ka)^2)).
- Frames: E_i (orthonormal components).  Transport j -> i: R_ij = polar( E_i expm(Gamma_mid . d) E_j^-1 ),
  d = X_j(image) - X_i; edge directions symmetrised so that R_ij n_j = -n_i exactly (exact anti-Hermitian hop).
  Spin lift U_ij = expm(s/4 Omega_ab g_a g_b), Omega = logm(R_ij), s fixed so that U (g.w) U^-1 = g.(R w).
- Antiperiodic spinors (edge signs from image offsets), Wilson r = 1, K = sum (|*e|/2)[g.n_i U - r U] + diag.
Metrics (depend on X[2] only; k = 2 pi n / L): 'const' (matrix), 'gauge' (pull-back of flat space by
x0 -> x0 + (eps/k) sin(k x2)), 'tt' (g01 = eps cos k x2), 'conf' (g = exp(2 eps cos k x2) I).
"""
import os
for _k in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS"): os.environ[_k] = "1"
import itertools
import numpy as np, scipy.sparse as sp
from scipy.spatial import Delaunay, ConvexHull, cKDTree
from scipy.linalg import expm, logm, polar
import exgc137 as A

GAM = A.GAM


class Metric:
    def __init__(self, kind, eps=0.0, n=1, L=4.0, M=None):
        self.kind, self.eps, self.L = kind, eps, L; self.k = 2 * np.pi * n / L; self.M = M

    def g(self, X):
        X = np.atleast_2d(X); n = len(X); I = np.broadcast_to(np.eye(4), (n, 4, 4)).copy()
        c = np.cos(self.k * X[:, 2]); e = self.eps
        if self.kind == 'flat': return I
        if self.kind == 'const': return np.broadcast_to(self.M, (n, 4, 4)).copy()
        if self.kind == 'gauge':
            J = I.copy(); J[:, 0, 2] += e * c; return np.einsum('nab,nac->nbc', J, J)
        if self.kind == 'tt':
            I[:, 0, 1] += e * c; I[:, 1, 0] += e * c; return I
        if self.kind == 'conf':
            return I * np.exp(2 * e * c)[:, None, None]
        raise ValueError(self.kind)

    def phi(self, X):
        """gauge only: the diffeomorphism to flat space."""
        Y = X.copy(); Y[:, 0] += self.eps / self.k * np.sin(self.k * X[:, 2]); return Y

    def sqrtg(self, X): return np.sqrt(np.linalg.det(self.g(X)))

    def E(self, X):
        w, v = np.linalg.eigh(self.g(X)); return np.einsum('nab,nb,ncb->nac', v, np.sqrt(w), v)

    def Gamma(self, X, h=1e-5):
        """Gamma[n, lam, mu, nu]."""
        X = np.atleast_2d(X); g = self.g(X); gi = np.linalg.inv(g); dg = np.zeros((len(X), 4, 4, 4))   # dg[n, mu, a, b] = d_mu g_ab
        for mu in range(4):
            dx = np.zeros(4); dx[mu] = h; dg[:, mu] = (self.g(X + dx) - self.g(X - dx)) / (2 * h)
        T = np.zeros((len(X), 4, 4, 4))
        for s_ in range(4):
            for m in range(4):
                for b in range(4):
                    T[:, s_, m, b] = dg[:, m, s_, b] + dg[:, b, s_, m] - dg[:, s_, m, b]
        return 0.5 * np.einsum('nls,nsmb->nlmb', gi, T)


def sample_points(met, L, rng):
    z = np.linspace(0, L, 2001); Xz = np.zeros((len(z), 4)); Xz[:, 2] = z; rmax = met.sqrtg(Xz).max() * 1.000001
    n = rng.poisson(rmax * L ** 4); X = rng.random((n, 4)) * L
    keep = rng.random(n) < met.sqrtg(X) / rmax; return X[keep]


_SPIN_SIGN = None


def spin_lift(R):
    global _SPIN_SIGN
    Om = np.real(logm(R)); Om = 0.5 * (Om - Om.T)
    gen = sum(Om[a, b] * GAM[a] @ GAM[b] for a in range(4) for b in range(4)) / 4
    if _SPIN_SIGN is None:
        for s in (1.0, -1.0):
            U = expm(s * gen); w = np.array([0.3, -0.7, 0.2, 0.5])
            if np.abs(U @ np.tensordot(w, GAM, 1) @ np.linalg.inv(U) - np.tensordot(R @ w, GAM, 1)).max() < 1e-8:
                _SPIN_SIGN = s; break
        if _SPIN_SIGN is None: raise RuntimeError('spin lift sign not found (R too far from identity?)')
    return expm(_SPIN_SIGN * gen)


class Curved:
    def __init__(self, X, met, L, Rc=None, spin=(-1, -1, -1, -1)):
        N = len(X); d = 4; self.N, self.L = N, L
        Es = met.E(X); smin = np.linalg.svd(Es, compute_uv=False).min()
        Rm = 2.4 if Rc is None else Rc; Rc = 3.6 / smin
        sh = np.array(list(itertools.product((-1, 0, 1), repeat=4)))
        Xt = (X[None] + L * sh[:, None]).reshape(-1, 4); idx = np.tile(np.arange(N), len(sh)); offs = np.repeat(sh, N, axis=0)
        keep = np.all((Xt > -Rc - 1e-9) & (Xt < L + Rc + 1e-9), axis=1); Xt, idx, offs = Xt[keep], idx[keep], offs[keep]
        tree = cKDTree(Xt); side = {}; self.incomplete = 0; Gi = met.Gamma(X)
        home_pos = np.where(np.all(offs == 0, axis=1))[0]; hp = np.empty(N, int); hp[idx[home_pos]] = home_pos
        for i in range(N):
            nb0 = np.array(tree.query_ball_point(X[i], Rc)); nb0 = nb0[nb0 != hp[i]]
            dX = Xt[nb0] - X[i]; dX = dX + 0.5 * np.einsum('lmn,km,kn->kl', Gi[i], dX, dX)     # normal coordinates (2nd order)
            Y0 = dX @ Es[i].T; r0 = np.linalg.norm(Y0, axis=1)
            for rr in (Rm, Rm * 1.35, 3.6):
                sel = r0 <= rr; nb = nb0[sel]; Y = Y0[sel]; P = np.vstack([np.zeros(4), Y])
                S = Delaunay(P, qhull_options="Qbb Qc Qz Q12 Qt").simplices; S = S[np.any(S == 0, axis=1)]
                Q = P[S]; Am = 2 * (Q[:, 1:] - Q[:, :1]); bb = (Q[:, 1:] ** 2).sum(2) - (Q[:, :1] ** 2).sum(2)
                cc = np.linalg.solve(Am, bb[..., None])[..., 0]; cr = np.linalg.norm(cc - Q[:, 0], axis=1)
                if np.all(np.linalg.norm(cc, axis=1) + cr <= rr): break
            else:
                self.incomplete += 1
            for a in np.unique(S[S != 0]):
                C = cc[np.any(S == a, axis=1)]; y = P[a]; l = np.linalg.norm(y); t = y / l
                Bp = np.linalg.svd(np.eye(4) - np.outer(t, t))[0][:, :3]
                try: s_ = ConvexHull(C @ Bp).volume
                except Exception: s_ = 0.0
                j = int(idx[nb[a - 1]]); o = tuple(int(x) for x in offs[nb[a - 1]])
                key = (i, j, o) if (i < j) else (j, i, tuple(-x for x in o))
                side.setdefault(key, {})[('lo' if i < j else 'hi')] = (s_, l, t)
        keys = sorted(side); self.keys = keys; E = len(keys)
        self.i = np.array([k[0] for k in keys]); self.j = np.array([k[1] for k in keys]); self.off = np.array([k[2] for k in keys])
        star = np.zeros(E); ell = np.zeros(E); self.onesided = 0
        for e, k in enumerate(keys):
            v = side[k]; ss = [v[s][0] if s in v else 0.0 for s in ('lo', 'hi')]; ll = [v[s][1] for s in ('lo', 'hi') if s in v]
            star[e] = 0.5 * (ss[0] + ss[1]); ell[e] = np.mean(ll); self.onesided += (len(v) == 1)
        self.star, self.l = star, ell
        self.V = np.zeros(N); np.add.at(self.V, self.i, ell * star / (2 * d)); np.add.at(self.V, self.j, ell * star / (2 * d))
        # transport and directions
        D = X[self.j] + L * self.off - X[self.i]; mid = X[self.i] + 0.5 * D; Gm = met.Gamma(mid); GI = Gi[self.i]; GJ = Gi[self.j]
        Ei, Ej = Es[self.i], Es[self.j]; self.R = np.zeros((E, 4, 4)); self.U = np.zeros((E, 4, 4), complex)
        self.ni = np.zeros((E, 4)); self.nj = np.zeros((E, 4)); orth = 0.0
        for e in range(E):
            P_ = expm(np.einsum('lmn,m->ln', Gm[e], D[e]))
            Rr = polar(Ei[e] @ P_ @ np.linalg.inv(Ej[e]))[0]
            if np.linalg.det(Rr) < 0: raise RuntimeError('improper transport')
            va = D[e] + 0.5 * np.einsum('lmn,m,n->l', GI[e], D[e], D[e]); vb = -D[e] + 0.5 * np.einsum('lmn,m,n->l', GJ[e], D[e], D[e])
            a_ = Ei[e] @ va; a_ /= np.linalg.norm(a_); b_ = Ej[e] @ vb; b_ /= np.linalg.norm(b_)
            nt = a_ - Rr @ b_; nt /= np.linalg.norm(nt); orth = max(orth, np.linalg.norm(a_ + Rr @ b_))
            self.R[e] = Rr; self.ni[e] = nt; self.nj[e] = -Rr.T @ nt; self.U[e] = spin_lift(Rr)
        self.dir_mismatch = float(orth)
        self.sgn = np.prod(np.where(self.off % 2 != 0, np.array(spin)[None, :], 1), axis=1).astype(float)
        self.zero_star = float(np.mean(star <= 1e-12))

    def operator(self, m, r=1.0):
        i, j = self.i, self.j; h = 0.5 * self.star; Uij = self.sgn[:, None, None] * self.U; Uji = np.conj(np.swapaxes(Uij, 1, 2))
        gi = np.einsum('ea,abc->ebc', self.ni, GAM); gj = np.einsum('ea,abc->ebc', self.nj, GAM)
        Bij = h[:, None, None] * (gi @ Uij - r * Uij); Bji = h[:, None, None] * (gj @ Uji - r * Uji)
        a4 = np.arange(4)
        def idx(a, b):
            return (((4 * a)[:, None, None] + a4[None, :, None] + 0 * a4[None, None, :]).ravel(),
                    ((4 * b)[:, None, None] + 0 * a4[None, :, None] + a4[None, None, :]).ravel())
        r1, c1 = idx(i, j); r2, c2 = idx(j, i)
        diag = np.zeros(self.N); np.add.at(diag, i, r * h); np.add.at(diag, j, r * h)
        dg = np.repeat(diag + m * self.V, 4).astype(complex)
        rows = np.concatenate([r1, r2, np.arange(4 * self.N)]); cols = np.concatenate([c1, c2, np.arange(4 * self.N)])
        return sp.coo_matrix((np.concatenate([Bij.ravel(), Bji.ravel(), dg]), (rows, cols)), shape=(4 * self.N, 4 * self.N)).tocsc()

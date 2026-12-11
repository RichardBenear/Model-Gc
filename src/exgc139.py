"""EX-GC139: curved random spinor substrate with EXACT geodesic cells.  CVM, our construction.
Same operator as exgc137b.Curved, but every vertex star is built in exact Riemann normal coordinates:
y_j = E_i v_ij, where v_ij is the initial velocity of the geodesic from x_i to x_j (inverse exponential map, found
by vectorised RK4 shooting with Newton), edge lengths are geodesic lengths, edge directions at both ends come from
the same geodesic, and spin transport is the parallel transport along that geodesic.  For any metric that is flat
space in other coordinates, the construction is then the flat construction exactly (up to the ODE tolerance).
Metrics depending on x2 only (exgc137b.Metric); Christoffels tabulated on a fine x2 grid.
"""
import os
for _k in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS"): os.environ[_k] = "1"
import itertools
import numpy as np, scipy.sparse as sp
from scipy.spatial import Delaunay, ConvexHull, cKDTree
from scipy.linalg import polar
import exgc137b as B


class GammaTable:
    """Christoffels of an x2-only metric, tabulated; only components that are ever nonzero are kept."""
    def __init__(self, met, L, M=20000):
        d = met.d; self.L, self.M, self.d = L, M, d; z = np.linspace(0, L, M + 1); X = np.zeros((M + 1, d)); X[:, 2] = z
        G = met.Gamma(X); self.z = z
        self.comps = [(l, m, k) for l in range(d) for m in range(d) for k in range(d) if np.abs(G[:, l, m, k]).max() > 1e-14]
        self.tab = [G[:, l, m, k] for (l, m, k) in self.comps]

    def vals(self, x):
        # non-finite / runaway coordinates (diverging far-pair shots) are mapped into the table; those pairs are
        # rejected by logmap's finiteness and residual checks, so converged pairs are unaffected
        t = np.nan_to_num(x[:, 2] % self.L, nan=0.0, posinf=0.0, neginf=0.0) * (self.M / self.L)
        i = np.clip(t.astype(np.int64), 0, self.M - 1); f = t - i; g = 1 - f
        return [g * tb[i] + f * tb[i + 1] for tb in self.tab]

    def __call__(self, x):
        out = np.zeros((len(x), self.d, self.d, self.d))
        for (l, m, k), g in zip(self.comps, self.vals(x)): out[:, l, m, k] = g
        return out

    def acc(self, x, v):
        a = np.zeros_like(v)
        for (l, m, k), g in zip(self.comps, self.vals(x)): a[:, l] -= g * v[:, m] * v[:, k]
        return a

    def gv(self, x, v):
        A = np.zeros((len(x), self.d, self.d))
        for (l, m, k), g in zip(self.comps, self.vals(x)): A[:, l, k] += g * v[:, m]
        return A


def _acc(G, x, v): return G.acc(x, v)


def integrate(G, x0, v0, ns, P0=None):
    """RK4 for x'' = -Gamma(x',x') on s in [0,1]; optionally transports P (n,d,d): P' = -Gamma(x') P."""
    h = 1.0 / ns; x, v = x0.copy(), v0.copy(); P = None if P0 is None else P0.copy()
    for _ in range(ns):
        if P is None:
            k1x, k1v = v, _acc(G, x, v)
            k2x, k2v = v + 0.5 * h * k1v, _acc(G, x + 0.5 * h * k1x, v + 0.5 * h * k1v)
            k3x, k3v = v + 0.5 * h * k2v, _acc(G, x + 0.5 * h * k2x, v + 0.5 * h * k2v)
            k4x, k4v = v + h * k3v, _acc(G, x + h * k3x, v + h * k3v)
        else:
            def fP(xx, vv, PP): return -np.einsum('nlk,nkc->nlc', G.gv(xx, vv), PP)
            k1x, k1v, k1P = v, _acc(G, x, v), fP(x, v, P)
            x2, v2, P2 = x + 0.5 * h * k1x, v + 0.5 * h * k1v, P + 0.5 * h * k1P
            k2x, k2v, k2P = v2, _acc(G, x2, v2), fP(x2, v2, P2)
            x3, v3, P3 = x + 0.5 * h * k2x, v + 0.5 * h * k2v, P + 0.5 * h * k2P
            k3x, k3v, k3P = v3, _acc(G, x3, v3), fP(x3, v3, P3)
            x4, v4, P4 = x + h * k3x, v + h * k3v, P + h * k3P
            k4x, k4v, k4P = v4, _acc(G, x4, v4), fP(x4, v4, P4)
            P = P + h / 6 * (k1P + 2 * k2P + 2 * k3P + k4P)
        x = x + h / 6 * (k1x + 2 * k2x + 2 * k3x + k4x); v = v + h / 6 * (k1v + 2 * k2v + 2 * k3v + k4v)
    return x, v, P


def logmap(G, xa, xb, ns=16, iters=12, tol=1e-11):
    """initial velocity v with exp_xa(v) = xb (coordinates; xb may be a periodic image).  Chord Newton (Jacobian
    from the first iterate), then damped full Newton for stragglers.  Returns v, max residual of converged pairs,
    and a mask of converged pairs (non-converged pairs are far candidates near conjugate points; callers drop them)."""
    with np.errstate(all='ignore'): return _logmap(G, xa, xb, ns, iters, tol)


def _logmap(G, xa, xb, ns, iters, tol):
    d = xa.shape[1]; D = xb - xa; v = D + 0.5 * np.einsum('nlmk,nm,nk->nl', G(xa), D, D); hfd = 1e-6; n0 = np.linalg.norm(D, axis=1)
    x1, _, _ = integrate(G, xa, v, ns); J = np.zeros((len(xa), d, d))
    for c in range(d):
        dv = np.zeros(d); dv[c] = hfd; J[:, :, c] = (integrate(G, xa, v + dv, ns)[0] - x1) / hfd
    Ji = np.linalg.inv(J); act = np.arange(len(xa)); ok = np.ones(len(xa), bool); X1 = x1.copy()
    for it in range(iters + 8):
        r = X1[act] - xb[act]; fin = np.all(np.isfinite(r), 1) & (np.linalg.norm(v[act], axis=1) < 3 * n0[act] + 1)
        ok[act[~fin]] = False; act = act[fin]; r = r[fin]
        bad = np.abs(r).max(1) >= tol
        if not bad.any(): break
        act = act[bad]; r = r[bad]
        if it < iters: step = np.einsum('nab,nb->na', Ji[act], r)
        else:
            Jb = np.zeros((len(act), d, d)); xc = X1[act]
            for c in range(d):
                dv = np.zeros(d); dv[c] = hfd; Jb[:, :, c] = (integrate(G, xa[act], v[act] + dv, ns)[0] - xc) / hfd
            step = np.linalg.lstsq if False else np.linalg.solve(Jb, r[..., None])[..., 0]
        sn = np.linalg.norm(step, axis=1); step *= np.minimum(1.0, 0.5 * n0[act] / np.maximum(sn, 1e-300))[:, None]
        v[act] -= step; X1[act], _, _ = integrate(G, xa[act], v[act], ns)
    res = np.abs(X1 - xb).max(1); ok &= np.isfinite(res) & (res < 1e-8)
    return v, float(res[ok].max()) if ok.any() else np.inf, ok


class Curved:
    def __init__(self, X, met, L, Rm=2.4, spin=None, ns=24):
        N, d = X.shape; self.N, self.L, self.d = N, L, d; spin = (-1,) * d if spin is None else spin; self.G = B.gam(d); nsp = self.G.shape[1]
        GT = GammaTable(met, L); Es = met.E(X); smin = np.linalg.svd(Es, compute_uv=False).min(); Rc = 3.8 / smin
        sh = np.array(list(itertools.product((-1, 0, 1), repeat=d)))
        Xt = (X[None] + L * sh[:, None]).reshape(-1, d); idx = np.tile(np.arange(N), len(sh)); offs = np.repeat(sh, N, axis=0)
        keep = np.all((Xt > -Rc - 1e-9) & (Xt < L + Rc + 1e-9), axis=1); Xt, idx, offs = Xt[keep], idx[keep], offs[keep]
        tree = cKDTree(Xt); hp = np.empty(N, int); home = np.where(np.all(offs == 0, axis=1))[0]; hp[idx[home]] = home
        Gi = met.Gamma(X)
        # candidate neighbours: approximate (2nd order) normal distance <= 3.8, then exact log maps for all of them
        pi, pk = [], []
        for i in range(N):
            nb = np.array(tree.query_ball_point(X[i], Rc)); nb = nb[nb != hp[i]]
            dX = Xt[nb] - X[i]; y = (dX + 0.5 * np.einsum('lmn,km,kn->kl', Gi[i], dX, dX)) @ Es[i].T
            nb = nb[np.linalg.norm(y, axis=1) <= 3.4]; pi.append(np.full(len(nb), i)); pk.append(nb)
        pi = np.concatenate(pi); pk = np.concatenate(pk)
        V, self.shoot_res, okp = logmap(GT, X[pi], Xt[pk], ns); self.dropped = int((~okp).sum())
        pi, pk, V = pi[okp], pk[okp], V[okp]
        Y = np.einsum('nab,nb->na', Es[pi], V)
        starts = np.concatenate([[0], np.cumsum(np.bincount(pi, minlength=N))])
        side = {}; self.incomplete = 0
        for i in range(N):
            a0, a1 = starts[i], starts[i + 1]; Yi = Y[a0:a1]; nb = pk[a0:a1]; r0 = np.linalg.norm(Yi, axis=1)
            for rr in (Rm, Rm * 1.35, 3.3):
                sel = np.where(r0 <= rr)[0]; P = np.vstack([np.zeros(d), Yi[sel]])
                S = Delaunay(P, qhull_options="Qbb Qc Qz Q12 Qt").simplices; S = S[np.any(S == 0, axis=1)]
                Q = P[S]; Am = 2 * (Q[:, 1:] - Q[:, :1]); bb = (Q[:, 1:] ** 2).sum(2) - (Q[:, :1] ** 2).sum(2)
                cc = np.linalg.solve(Am, bb[..., None])[..., 0]; cr = np.linalg.norm(cc - Q[:, 0], axis=1)
                if np.all(np.linalg.norm(cc, axis=1) + cr <= rr): break
            else:
                self.incomplete += 1
            for a in np.unique(S[S != 0]):
                C = cc[np.any(S == a, axis=1)]; y = P[a]; l = np.linalg.norm(y); t = y / l
                Bp = np.linalg.svd(np.eye(d) - np.outer(t, t))[0][:, :d - 1]
                try: s_ = ConvexHull(C @ Bp).volume if d > 2 else float(np.ptp(C @ Bp))
                except Exception: s_ = 0.0
                q = nb[sel[a - 1]]; j = int(idx[q]); o = tuple(int(x) for x in offs[q])
                key = (i, j, o) if (i < j) else (j, i, tuple(-x for x in o))
                side.setdefault(key, {})['lo' if i < j else 'hi'] = (s_, l)
        keys = sorted(side); E = len(keys); self.keys = keys
        self.i = np.array([k[0] for k in keys]); self.j = np.array([k[1] for k in keys]); self.off = np.array([k[2] for k in keys])
        star = np.zeros(E); ell = np.zeros(E); self.onesided = 0
        for e, k in enumerate(keys):
            v = side[k]; star[e] = 0.5 * sum(v[s][0] for s in v); ell[e] = np.mean([v[s][1] for s in v]); self.onesided += (len(v) == 1)
        self.star, self.l = star, ell
        self.V = np.zeros(N); np.add.at(self.V, self.i, ell * star / (2 * d)); np.add.at(self.V, self.j, ell * star / (2 * d))
        # one geodesic per edge (i -> image of j): directions at both ends + parallel transport
        xa = X[self.i]; xb = X[self.j] + L * self.off; ve, res2, oke = logmap(GT, xa, xb, ns); self.shoot_res = max(self.shoot_res, res2)
        if not oke.all(): raise RuntimeError('edge geodesic did not converge')
        P0 = np.broadcast_to(np.eye(d), (E, d, d)).copy(); x1, v1, P = integrate(GT, xa, ve, ns, P0)    # P: transport i -> j
        Ei, Ej = Es[self.i], Es[self.j]
        a_ = np.einsum('nab,nb->na', Ei, ve); a_ /= np.linalg.norm(a_, axis=1)[:, None]
        b_ = np.einsum('nab,nb->na', Ej, -v1); b_ /= np.linalg.norm(b_, axis=1)[:, None]
        self.R = np.zeros((E, d, d)); self.U = np.zeros((E, nsp, nsp), complex); self.ni = np.zeros((E, d)); self.nj = np.zeros((E, d)); mis = 0.0
        Pinv = np.linalg.inv(P)
        for e in range(E):
            Rr = polar(Ei[e] @ Pinv[e] @ np.linalg.inv(Ej[e]))[0]          # frame j -> frame i
            nt = a_[e] - Rr @ b_[e]; nt /= np.linalg.norm(nt); mis = max(mis, np.linalg.norm(a_[e] + Rr @ b_[e]))
            self.R[e] = Rr; self.ni[e] = nt; self.nj[e] = -Rr.T @ nt; self.U[e] = B.spin_lift(Rr)
        self.dir_mismatch = float(mis)
        self.sgn = np.prod(np.where(self.off % 2 != 0, np.array(spin)[None, :], 1), axis=1).astype(float)
        self.zero_star = float(np.mean(star <= 1e-12))

    operator = B.Curved.operator

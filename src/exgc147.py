"""EX-GC147 engine: fast linear-response geometry for the 4D exact-geodesic random spinor substrate (exgc139).
CVM, our construction.  Plan: spec/EX-GC147_plan.md.

Reference build (Combi, metric at eps = 0): exactly the exgc139 construction, recording for every vertex its
candidate neighbours, the Delaunay simplices of its star, the triangulation of every Voronoi facet hull, and a
Delaunay margin (smallest gap, over the star's simplices, between a candidate point and the circumsphere).
Nearby metric (Geo, eps = +-delta): vertices whose margin exceeds kappa * delta keep their combinatorics and only
the geometry is re-evaluated (vectorised): exact geodesic normal coordinates of the star neighbours, circumcentres,
facet volumes from the recorded triangulations.  "Risky" vertices (small margin, where a Delaunay flip may occur)
are rebuilt exactly as in exgc139 (all candidates shot, local Delaunay, hulls).  Edges: two sides averaged, one
geodesic per edge for directions and transport, as exgc139.  G1 checks the result against the full exgc139 build.
"""
import os
for _k in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS"): os.environ[_k] = "1"
import itertools
import numpy as np
from scipy.spatial import Delaunay, ConvexHull, cKDTree
import exgc137b as B, exgc139 as N

RM = 2.4
GMAX = 0.1


def star_full(Yi, d, Rm=RM):
    """exgc139 per-vertex star: returns sel, S (rows of P, 0 = centre), P, cc, cr, ok."""
    r0 = np.linalg.norm(Yi, axis=1)
    for rr in (Rm, Rm * 1.35, 3.3):
        sel = np.where(r0 <= rr)[0]; P = np.vstack([np.zeros(d), Yi[sel]])
        S = Delaunay(P, qhull_options="Qbb Qc Qz Q12 Qt").simplices; S = S[np.any(S == 0, axis=1)]
        Q = P[S]; Am = 2 * (Q[:, 1:] - Q[:, :1]); bb = (Q[:, 1:] ** 2).sum(2) - (Q[:, :1] ** 2).sum(2)
        cc = np.linalg.solve(Am, bb[..., None])[..., 0]; cr = np.linalg.norm(cc - Q[:, 0], axis=1)
        if np.all(np.linalg.norm(cc, axis=1) + cr <= rr): return sel, S, P, cc, cr, True
    return sel, S, P, cc, cr, False


def facet(C, y, d):
    l = np.linalg.norm(y); t = y / l; Bp = np.linalg.svd(np.eye(d) - np.outer(t, t))[0][:, :d - 1]
    try:
        h = ConvexHull(C @ Bp); return h.volume, l, h.simplices
    except Exception:
        return 0.0, l, np.zeros((0, 3), int)


LOGMAP_CHUNK = int(os.environ.get('GC147_LOGMAP_CHUNK', 0))
TRI_CHUNK = int(os.environ.get('GC147_TRI_CHUNK', 0))          # 0 = one block (original); >0 = triangles per block     # 0 = one call (original); >0 = pairs per call (lower peak memory)


def _logmap_chunked(GT, A, Bp, ns):
    if not LOGMAP_CHUNK or len(A) <= LOGMAP_CHUNK:
        V, _, ok = N.logmap(GT, A, Bp, ns); return V, ok
    Vs, oks = [], []
    for a in range(0, len(A), LOGMAP_CHUNK):
        V, _, ok = N.logmap(GT, A[a:a + LOGMAP_CHUNK], Bp[a:a + LOGMAP_CHUNK], ns); Vs.append(V); oks.append(ok)
    return np.concatenate(Vs), np.concatenate(oks)


def _logmap3(GT, A, Bp, ns):
    """N.logmap in chunks of LOGMAP_CHUNK pairs (pairs are independent; identical results, lower peak memory)."""
    if not LOGMAP_CHUNK or len(A) <= LOGMAP_CHUNK: return N.logmap(GT, A, Bp, ns)
    Vs, rs, oks = [], [], []
    for a in range(0, len(A), LOGMAP_CHUNK):
        V, r, ok = N.logmap(GT, A[a:a + LOGMAP_CHUNK], Bp[a:a + LOGMAP_CHUNK], ns); Vs.append(V); oks.append(ok)
        if ok.any(): rs.append(r)
    return np.concatenate(Vs), (max(rs) if rs else np.inf), np.concatenate(oks)


def _lz(L):
    """x2 period: L itself, or L[2] for a rectangular box given per direction (EX-GC155)."""
    return float(L[2]) if np.ndim(L) else L


class Combi:
    def __init__(self, X, met, L, ns=24, spin=None):
        N_, d = X.shape; self.N, self.L, self.d, self.ns = N_, L, d, ns; self.spin = (-1,) * d if spin is None else spin
        GT = N.GammaTable(met, _lz(L)); Es = met.E(X); smin = np.linalg.svd(Es, compute_uv=False).min(); Rc = 3.8 / smin
        sh = np.array(list(itertools.product((-1, 0, 1), repeat=d)))
        Xt = (X[None] + L * sh[:, None]).reshape(-1, d); idx = np.tile(np.arange(N_), len(sh)); offs = np.repeat(sh, N_, axis=0)
        keep = np.all((Xt > -Rc - 1e-9) & (Xt < L + Rc + 1e-9), axis=1); Xt, idx, offs = Xt[keep], idx[keep], offs[keep]
        tree = cKDTree(Xt); hp = np.empty(N_, int); home = np.where(np.all(offs == 0, axis=1))[0]; hp[idx[home]] = home
        Gi = met.Gamma(X); pi, pk = [], []
        for i in range(N_):
            nb = np.array(tree.query_ball_point(X[i], Rc)); nb = nb[nb != hp[i]]
            dX = Xt[nb] - X[i]; y = (dX + 0.5 * np.einsum('lmn,km,kn->kl', Gi[i], dX, dX)) @ Es[i].T
            nb = nb[np.linalg.norm(y, axis=1) <= 3.4]; pi.append(np.full(len(nb), i)); pk.append(nb)
        pi = np.concatenate(pi); pk = np.concatenate(pk)
        V, okp = _logmap_chunked(GT, X[pi], Xt[pk], ns); pi, pk, V = pi[okp], pk[okp], V[okp]
        Y = np.einsum('nab,nb->na', Es[pi], V); starts = np.concatenate([[0], np.cumsum(np.bincount(pi, minlength=N_))])
        self.c_j, self.c_o, self.c_start = idx[pk], offs[pk], starts          # candidates (for risky rebuilds)
        self.nb_v, self.nb_c = [], []
        simp, simp_v, self.f_row, self.f_v, tris = [], [], [], [], []; gaps, cc0, near_s, near_c = [], [], [], []; self.margin = np.zeros(N_); self.incomplete = 0
        for i in range(N_):
            a0, a1 = starts[i], starts[i + 1]; Yi = Y[a0:a1]; sel, S, P, cc, cr, ok = star_full(Yi, d)
            self.incomplete += (not ok)
            used = np.unique(S[S != 0]); base = len(self.nb_v); loc = {int(a): base + k for k, a in enumerate(used)}
            for a in used: self.nb_v.append(i); self.nb_c.append(a0 + sel[a - 1])
            soff = len(simp)
            for s in S: simp.append([(-1 if a == 0 else loc[int(a)]) for a in s]); simp_v.append(i)
            Dm = np.linalg.norm(Yi[None, :, :] - cc[:, None, :], axis=2) - cr[:, None]
            for r_, s in enumerate(S):
                for a in s:
                    if a != 0: Dm[r_, sel[a - 1]] = np.inf
            self.margin[i] = float(np.min(Dm)) if Dm.size else np.inf
            gaps.append(np.min(Dm, axis=1) if len(S) else np.zeros(0)); cc0.append(np.asarray(cc, float).reshape(-1, d))
            rs, cs = np.where(Dm < GMAX)                    # near candidates of each simplex (candidate row a0 + sel?)
            near_s.append(soff + rs); near_c.append(a0 + cs)
            for a in used:
                rows = np.where(np.any(S == a, axis=1))[0]; _, _, tri = facet(cc[rows], P[a], d)
                fid = len(self.f_row); self.f_row.append(loc[int(a)]); self.f_v.append(i)
                tri = np.asarray(tri, dtype=np.int64).reshape(-1, d - 1)
                if len(tri): tris.append(np.column_stack([np.full(len(tri), fid), soff + rows[tri]]))
        self.nb_v = np.array(self.nb_v); self.nb_c = np.array(self.nb_c); self.simp = np.array(simp, dtype=np.int32); self.simp_v = np.array(simp_v)
        self.f_row = np.array(self.f_row); self.f_v = np.array(self.f_v); self.tri = (np.concatenate(tris) if tris else np.zeros((0, 4))).astype(np.int32).reshape(-1, 4)
        self.nb_j = self.c_j[self.nb_c]; self.nb_o = self.c_o[self.nb_c]; self.gap = np.concatenate(gaps) if gaps else np.zeros(0); self.cc0 = np.concatenate(cc0) if cc0 else np.zeros((0, d))
        self.Y0 = Y[self.nb_c]; self.near_s = np.concatenate(near_s).astype(np.int64) if near_s else np.zeros(0, np.int64); self.near_c = np.concatenate(near_c).astype(np.int64) if near_c else np.zeros(0, np.int64)
        self.Yc0 = Y; rowof = -np.ones(len(Y), np.int64); rowof[self.nb_c] = np.arange(len(self.nb_c)); self.near_row = rowof[self.near_c]


class Geo:
    def __init__(self, cb, X, met, safety=3.0, risky=None):
        """Pass 1: geometry of the recorded combinatorics everywhere.  A vertex is risky if any of its simplices could
        have lost the empty-sphere property: gap0 <= |d cc| + |d r| + safety * max |dY| (its star rows).  Pass 2
        rebuilds risky vertices exactly (risky may also be given)."""
        d, L, ns = cb.d, cb.L, cb.ns; GT = N.GammaTable(met, _lz(L)); Es = met.E(X); self.N = cb.N; self.G = B.gam(d)
        if risky is None:
            xa = X[cb.nb_v]; xb = X[cb.nb_j] + L * cb.nb_o; V, _, ok = _logmap3(GT, xa, xb, ns)
            if not ok.all(): raise RuntimeError('star geodesic did not converge')
            Y1 = np.einsum('nab,nb->na', Es[cb.nb_v], V); dY = np.linalg.norm(Y1 - cb.Y0, axis=1)
            dYv = np.zeros(cb.N); np.maximum.at(dYv, cb.nb_v, dY)
            Sg = cb.simp; P = np.where((Sg >= 0)[..., None], Y1[np.maximum(Sg, 0)], 0.0)
            c0 = np.argmax(Sg < 0, axis=1); Q = P.copy(); ar = np.arange(len(Q)); Q[ar, c0] = P[:, 0]; Q[:, 0] = 0.0
            Am = 2 * (Q[:, 1:] - Q[:, :1]); bb = (Q[:, 1:] ** 2).sum(2) - (Q[:, :1] ** 2).sum(2)
            cc1 = np.linalg.solve(Am, bb[..., None])[..., 0]
            dc = np.linalg.norm(cc1 - cb.cc0, axis=1); dr = np.abs(np.linalg.norm(cc1, axis=1) - np.linalg.norm(cb.cc0, axis=1))
            slack = safety * dYv[cb.simp_v]
            bad = (dc + dr + slack) >= GMAX                   # sphere moved too far for the near list to be complete
            ns_, nr_ = cb.near_s, cb.near_row; star_m = nr_ >= 0
            uc = np.unique(cb.near_c[~star_m]); own = np.searchsorted(cb.c_start, uc, side='right') - 1
            Vc, _, okc = _logmap3(GT, X[own], X[cb.c_j[uc]] + L * cb.c_o[uc], ns)
            Pc = np.full((len(cb.Yc0), d), np.inf); Pc[uc[okc]] = np.einsum('nab,nb->na', Es[own[okc]], Vc[okc])
            self.nnear = int(len(uc))
            p = np.where(star_m[:, None], Y1[np.maximum(nr_, 0)], Pc[cb.near_c])
            g = np.linalg.norm(p - cc1[ns_], axis=1) - np.linalg.norm(cc1[ns_], axis=1) - 1e-9
            bad[ns_[g <= 0]] = True
            risky = np.zeros(cb.N, bool); risky[cb.simp_v[bad]] = True
            del xa, xb, V, Y1, dY, dYv, Sg, P, c0, Q, ar, Am, bb, cc1, dc, dr, slack, bad, Vc, Pc, p, g   # memory
        self.risky = risky; self.nrisky = int(risky.sum())
        safe_rows = ~risky[cb.nb_v]; res = 0.0
        Y = np.zeros((len(cb.nb_v), d))
        if safe_rows.any():
            xa = X[cb.nb_v[safe_rows]]; xb = X[cb.nb_j[safe_rows]] + L * cb.nb_o[safe_rows]; V, res, ok = _logmap3(GT, xa, xb, ns)
            if not ok.all(): raise RuntimeError('star geodesic did not converge')
            Y[safe_rows] = np.einsum('nab,nb->na', Es[cb.nb_v[safe_rows]], V)
        sides = {}
        sm = ~risky[cb.simp_v]; Sg = cb.simp[sm]; P = np.where((Sg >= 0)[..., None], Y[np.maximum(Sg, 0)], 0.0)
        c0 = np.argmax(Sg < 0, axis=1); Q = P.copy(); ar = np.arange(len(Q)); Q[ar, c0] = P[:, 0]; Q[:, 0] = 0.0
        Am = 2 * (Q[:, 1:] - Q[:, :1]); bb = (Q[:, 1:] ** 2).sum(2) - (Q[:, :1] ** 2).sum(2)
        cc = np.zeros((len(cb.simp), d)); cc[sm] = np.linalg.solve(Am, bb[..., None])[..., 0]
        fm = ~risky[cb.f_v]; fid = np.where(fm)[0]
        y = Y[cb.f_row[fid]]; l = np.linalg.norm(y, axis=1); t = y / l[:, None]
        Bp = np.zeros((len(cb.f_row), d, d - 1)); Bp[fid] = np.linalg.svd(np.eye(d)[None] - t[:, :, None] * t[:, None, :])[0][:, :, :d - 1]
        T = cb.tri[fm[cb.tri[:, 0]]]; CH_ = TRI_CHUNK or max(len(T), 1)
        qfc = lambda a: np.einsum('nka,nab->nkb', cc[T[a:a + CH_, 1:]], Bp[T[a:a + CH_, 0]])
        cen = np.zeros((len(cb.f_row), d - 1)); cnt = np.zeros(len(cb.f_row))
        for a in range(0, len(T), CH_): np.add.at(cen, T[a:a + CH_, 0], qfc(a).mean(1)); np.add.at(cnt, T[a:a + CH_, 0], 1.0)
        cen /= np.maximum(cnt, 1)[:, None]; star_f = np.zeros(len(cb.f_row))
        for a in range(0, len(T), CH_): np.add.at(star_f, T[a:a + CH_, 0], np.abs(np.linalg.det(qfc(a) - cen[T[a:a + CH_, 0]][:, None, :])) / 6.0)
        lf = np.zeros(len(cb.f_row)); lf[fid] = l
        del T, Bp, cc, P, Q, Am, bb, Sg, y, t, Y                         # memory (only star_f, lf needed below)
        for f in fid:
            r = cb.f_row[f]; i = int(cb.nb_v[r]); j = int(cb.nb_j[r]); o = tuple(int(x) for x in cb.nb_o[r])
            key = (i, j, o) if i < j else (j, i, tuple(-x for x in o)); sides.setdefault(key, {})['lo' if i < j else 'hi'] = (star_f[f], lf[f])
        self.incomplete = 0
        for i in np.where(risky)[0]:
            a0, a1 = cb.c_start[i], cb.c_start[i + 1]; xb = X[cb.c_j[a0:a1]] + L * cb.c_o[a0:a1]
            Vv, _, okk = _logmap3(GT, np.repeat(X[i:i + 1], a1 - a0, axis=0), xb, ns)
            Yi = np.einsum('ab,nb->na', Es[i], Vv[okk]); jj = cb.c_j[a0:a1][okk]; oo = cb.c_o[a0:a1][okk]
            sel, S, Pp, ccv, crv, ok2 = star_full(Yi, d); self.incomplete += (not ok2)
            for a in np.unique(S[S != 0]):
                rows = np.where(np.any(S == a, axis=1))[0]; s_, l_, _ = facet(ccv[rows], Pp[a], d)
                j = int(jj[sel[a - 1]]); o = tuple(int(x) for x in oo[sel[a - 1]])
                key = (i, j, o) if i < j else (j, i, tuple(-x for x in o)); sides.setdefault(key, {})['lo' if i < j else 'hi'] = (s_, l_)
        keys = sorted(sides); E = len(keys); self.keys = keys
        self.i = np.array([k[0] for k in keys]); self.j = np.array([k[1] for k in keys]); self.off = np.array([k[2] for k in keys])
        star = np.zeros(E); ell = np.zeros(E); self.onesided = 0
        for e, k in enumerate(keys):
            v = sides[k]; star[e] = 0.5 * sum(v[s][0] for s in v); ell[e] = np.mean([v[s][1] for s in v]); self.onesided += (len(v) == 1)
        self.star, self.l = star, ell
        self.V = np.zeros(cb.N); np.add.at(self.V, self.i, ell * star / (2 * d)); np.add.at(self.V, self.j, ell * star / (2 * d))
        xa = X[self.i]; xb = X[self.j] + L * self.off; ve, res2, oke = _logmap3(GT, xa, xb, ns)
        if not oke.all(): raise RuntimeError('edge geodesic did not converge')
        P0 = np.broadcast_to(np.eye(d), (E, d, d)).copy(); x1, v1, Pt = N.integrate(GT, xa, ve, ns, P0)
        Ei, Ej = Es[self.i], Es[self.j]
        a_ = np.einsum('nab,nb->na', Ei, ve); a_ /= np.linalg.norm(a_, axis=1)[:, None]
        b_ = np.einsum('nab,nb->na', Ej, -v1); b_ /= np.linalg.norm(b_, axis=1)[:, None]
        M = Ei @ np.linalg.inv(Pt) @ np.linalg.inv(Ej); Uu, _, Vt = np.linalg.svd(M); Rr = Uu @ Vt
        nt = a_ - np.einsum('nab,nb->na', Rr, b_); nt /= np.linalg.norm(nt, axis=1)[:, None]
        self.R = Rr; self.ni = nt; self.nj = -np.einsum('nba,nb->na', Rr, nt); self.U = spin_lift_batch(Rr)
        self.sgn = np.prod(np.where(self.off % 2 != 0, np.array(cb.spin)[None, :], 1), axis=1).astype(float)
        self.shoot_res = max(res, res2)

    operator = B.Curved.operator


def spin_lift_batch(R):
    """Spin(4) lift of rotations near the identity: U = exp(s/4 Omega_ab g_a g_b), Omega = log R (batched)."""
    w, v = np.linalg.eig(R); Om = np.real(np.einsum('nab,nb,nbc->nac', v, np.log(w), np.linalg.inv(v)))
    Om = 0.5 * (Om - np.swapaxes(Om, 1, 2)); G_ = B.gam(4); gen = np.einsum('nab,aij,bjk->nik', Om, G_, G_) / 4
    if 4 not in B._SPIN_SIGN:
        from scipy.linalg import expm
        Gg = np.zeros((4, 4)); Gg[0, 1], Gg[1, 0], Gg[2, 3], Gg[3, 2] = 0.3, -0.3, 0.2, -0.2; B.spin_lift(expm(Gg))
    wg, vg = np.linalg.eig(B._SPIN_SIGN[4] * gen)
    return np.einsum('nab,nb,nbc->nac', vg, np.exp(wg), np.linalg.inv(vg))

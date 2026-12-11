"""EX-GC136 engine (exploratory): spinor (2-component Dirac) fields on a 2D random substrate with frames and a spin
connection read off the geometry.  Sites = points; links = Delaunay edges; weights from the Voronoi dual:
  (M psi)_i = sum_j (l*_ij / 2) (sigma . n_ij) U_ij psi_j          (anti-Hermitian; D = A^-1 M)
  (W psi)_i = sum_j (r l*_ij / 2) (psi_i - U_ij psi_j)             (Wilson term, Hermitian)
n_ij = unit tangent at i towards j in i's frame; U_ij = exp(-i theta_ij sigma3 / 2), theta_ij = angle of j's frame
parallel-transported to i (Levi-Civita), lifted to spinors with a Z2 fix so every triangle holonomy is exp(-i Omega/2).
Surfaces: unit sphere (exact Dirac spectrum +-(n+1), multiplicity 2(n+1)) and flat tori (box matrix B, spin structure
by sign of wrapping links).  CVM, our construction.
"""
import os
for _k in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS"): os.environ[_k] = "1"
import numpy as np
from collections import deque
from scipy.spatial import ConvexHull, SphericalVoronoi, Delaunay

S1 = np.array([[0, 1], [1, 0]], complex); S2 = np.array([[0, -1j], [1j, 0]]); S3 = np.diag([1.0 + 0j, -1.0])


def Uof(th): return np.array([[np.exp(-0.5j * th), 0], [0, np.exp(0.5j * th)]])


def z2_fix(tris, edges, hol_parity):
    """Return set of edge indices to flip so that each triangle's odd parity is removed (pairs via dual BFS)."""
    E = {e: k for k, e in enumerate(edges)}; nt = len(tris)
    adj = [[] for _ in range(nt)]; owner = {}
    for t, (a, b, c) in enumerate(tris):
        for u, v in ((a, b), (b, c), (c, a)):
            key = (min(u, v), max(u, v)); owner.setdefault(key, []).append(t)
    for key, ts in owner.items():
        if len(ts) == 2: adj[ts[0]].append((ts[1], E[key])); adj[ts[1]].append((ts[0], E[key]))
    odd = [t for t in range(nt) if hol_parity[t]]; flips = set()
    while odd:
        s = odd.pop(); prev = {s: None}; q = deque([s]); tgt = None; oset = set(odd)
        while q:
            t = q.popleft()
            if t in oset: tgt = t; break
            for u, e in adj[t]:
                if u not in prev: prev[u] = (t, e); q.append(u)
        assert tgt is not None, 'odd total parity'
        odd.remove(tgt); t = tgt
        while prev[t] is not None:
            p, e = prev[t]; flips ^= {e}; t = p
    return flips


class Surface:
    """Generic: points X (n,3) on surface, tangent frames F (n,2,3), triangles, per-edge geometry supplied by subclass."""

    def build(self, r=0.0):
        n = self.n; M = np.zeros((2 * n, 2 * n), complex); W = np.zeros((2 * n, 2 * n), complex)
        for k, (i, j) in enumerate(self.edges):
            ls = self.lstar[k]; Uij = Uof(self.theta[k]) * self.sgn[k]; Uji = Uij.conj().T
            nij = self.nvec[k][0]; nji = self.nvec[k][1]
            M[2*i:2*i+2, 2*j:2*j+2] += 0.5 * ls * (nij[0] * S1 + nij[1] * S2) @ Uij
            M[2*j:2*j+2, 2*i:2*i+2] += 0.5 * ls * (nji[0] * S1 + nji[1] * S2) @ Uji
            if r:
                W[2*i:2*i+2, 2*i:2*i+2] += 0.5 * r * ls * np.eye(2); W[2*j:2*j+2, 2*j:2*j+2] += 0.5 * r * ls * np.eye(2)
                W[2*i:2*i+2, 2*j:2*j+2] -= 0.5 * r * ls * Uij; W[2*j:2*j+2, 2*i:2*i+2] -= 0.5 * r * ls * Uji
        return M, W

    def fix_spin(self, target):
        """target[t] = required holonomy angle Omega_t (mod 4 pi lift) for each triangle; set self.sgn."""
        E = {e: k for k, e in enumerate(self.edges)}; par = []
        for t, (a, b, c) in enumerate(self.tris):
            s = 0.0
            for u, v in ((a, b), (b, c), (c, a)):           # loop a->b->c->a: transport around = product U_ab U_bc U_ca
                k = E[(min(u, v), max(u, v))]; s += self.theta[k] if u < v else -self.theta[k]
            # spinor holonomy exp(-i s/2) must equal exp(-i Omega/2) (up to the orientation sign convention, same for all)
            m = (s - target[t]) / (2 * np.pi); par.append(int(round(m)) % 2)
        self.sgn = np.ones(len(self.edges))
        for e in z2_fix(self.tris, self.edges, par): self.sgn[e] *= -1
        self.parity_defects = int(sum(par))


class Sphere(Surface):
    def __init__(self, N, rng, frames='smooth'):
        X = rng.normal(size=(N, 3)); X /= np.linalg.norm(X, axis=1)[:, None]; self.X = X; self.n = N
        hull = ConvexHull(X); tris = []
        for s in hull.simplices:                            # orient outward (counter-clockwise seen from outside)
            a, b, c = s
            if np.dot(np.cross(X[b] - X[a], X[c] - X[a]), X[a]) < 0: b, c = c, b
            tris.append((a, b, c))
        self.tris = tris
        sv = SphericalVoronoi(X); sv.sort_vertices_of_regions(); self.A = sv.calculate_areas()
        # frames
        if frames == 'smooth':
            ref = np.array([0.3, 0.5, 0.81]); ref /= np.linalg.norm(ref)
            e1 = ref[None] - (X @ ref)[:, None] * X
        else:
            g = rng.normal(size=(N, 3)); e1 = g - np.sum(g * X, 1)[:, None] * X
        e1 /= np.linalg.norm(e1, axis=1)[:, None]; e2 = np.cross(X, e1); self.F = np.stack([e1, e2], 1)
        # circumcentres (outward unit normals) per triangle
        cc = []
        for a, b, c in tris:
            v = np.cross(X[b] - X[a], X[c] - X[a]); cc.append(v / np.linalg.norm(v))
        cc = np.array(cc); own = {}
        for t, (a, b, c) in enumerate(tris):
            for u, v in ((a, b), (b, c), (c, a)): own.setdefault((min(u, v), max(u, v)), []).append(t)
        self.edges = sorted(own); self.lstar = []; self.theta = []; self.nvec = []; self.ell = []
        for (i, j) in self.edges:
            t1, t2 = own[(i, j)]; self.lstar.append(np.arccos(np.clip(cc[t1] @ cc[t2], -1, 1)))
            self.ell.append(np.arccos(np.clip(X[i] @ X[j], -1, 1)))
            tij = X[j] - (X[j] @ X[i]) * X[i]; tij /= np.linalg.norm(tij)
            tji = X[i] - (X[i] @ X[j]) * X[j]; tji /= np.linalg.norm(tji)
            self.nvec.append((self.F[i] @ tij, self.F[j] @ tji))
            # transport e1_j to T_i along the geodesic j -> i: rotation about axis X_j x X_i by angle beta
            ax = np.cross(X[j], X[i]); s = np.linalg.norm(ax); ax /= s; beta = np.arctan2(s, X[i] @ X[j])
            v = self.F[j, 0]; Rv = v * np.cos(beta) + np.cross(ax, v) * np.sin(beta) + ax * (ax @ v) * (1 - np.cos(beta))
            self.theta.append(np.arctan2(Rv @ self.F[i, 1], Rv @ self.F[i, 0]))
        self.lstar = np.array(self.lstar); self.theta = np.array(self.theta); self.ell = np.array(self.ell)
        # solid angle (= curvature integral) of each geodesic triangle
        om = []
        for a, b, c in tris:
            num = X[a] @ np.cross(X[b], X[c]); den = 1 + X[a] @ X[b] + X[b] @ X[c] + X[c] @ X[a]
            om.append(2 * np.arctan2(num, den))
        self.omega = np.array(om)


def spectrum(S, r=0.0):
    M, W = S.build(r); a = np.repeat(S.A, 2) ** -0.5; H = a[:, None] * (M + W) * a[None, :]
    return np.sort(np.linalg.svd(H, compute_uv=False)), float(np.abs(M + M.conj().T).max())


def cot(a, b):
    return np.dot(a, b) / abs(a[0] * b[1] - a[1] * b[0])


class Torus(Surface):
    """Flat torus R^2 / B Z^2.  u: fractional points (n,2).  tris_frac: optional fixed (labelled) triangles given as
    (T,3) vertex ids + (T,3,2) unwrapped fractional coords; otherwise periodic Delaunay in the metric of B.
    spin = (sx, sy): +1 periodic, -1 antiperiodic.  frames: 'global' or 'random' (then Z2 fix applied)."""

    def __init__(self, u, B, tris=None, spin=(-1, -1), frames='global', rng=None):
        self.n = n = len(u); B = np.asarray(B, float); self.B = B
        if tris is None:
            sh = np.array([(i, j) for i in (-1, 0, 1) for j in (-1, 0, 1)], float)
            Ut = (u[None] + sh[:, None]).reshape(-1, 2); idx = np.tile(np.arange(n), 9)
            S = Delaunay(Ut @ B.T, qhull_options="Qbb Qc Qz Q12").simplices
            cen = Ut[S].mean(1); keep = np.all((cen >= 0) & (cen < 1), axis=1); S = S[keep]
            ids, P = idx[S], Ut[S]
        else:
            ids, P = tris
        phi = np.zeros(n) if frames == 'global' else rng.uniform(-np.pi, np.pi, n)
        acc = {}; self.tris = []; tri_keys = []
        for t in range(len(ids)):
            v = list(ids[t]); p = P[t] @ B.T
            if (p[1, 0] - p[0, 0]) * (p[2, 1] - p[0, 1]) - (p[1, 1] - p[0, 1]) * (p[2, 0] - p[0, 0]) < 0:
                v = [v[0], v[2], v[1]]; p = p[[0, 2, 1]]; Pf = P[t][[0, 2, 1]]
            else: Pf = P[t]
            keys = []
            for a, b, c in ((0, 1, 2), (1, 2, 0), (2, 0, 1)):
                # edge a-b, opposite vertex c
                off = np.round((Pf[b] - Pf[a]) - (u[v[b]] - u[v[a]])).astype(int)
                i, j = v[a], v[b]; o = tuple(off)
                if (i, o) > (j, tuple(-off)) and i != j or (i > j): i, j, o = j, i, tuple(-off)
                key = (i, j, o); w = 0.5 * cot(p[a] - p[c], p[b] - p[c]) * np.linalg.norm(p[b] - p[a])
                acc[key] = acc.get(key, 0.0) + w; keys.append(key)
            self.tris.append(tuple(v)); tri_keys.append(keys)
        self.keys = sorted(acc); self.edges = list(range(len(self.keys)))
        kidx = {k: e for e, k in enumerate(self.keys)}
        self.lstar = np.array([acc[k] for k in self.keys]); self.theta = np.zeros(len(self.keys)); self.nvec = []; self.ell = []
        sgn0 = np.ones(len(self.keys))
        for e, (i, j, o) in enumerate(self.keys):
            d = (u[j] + np.array(o) - u[i]) @ B.T; L = np.linalg.norm(d); t = d / L; self.ell.append(L)
            Ri = np.array([[np.cos(phi[i]), np.sin(phi[i])], [-np.sin(phi[i]), np.cos(phi[i])]])
            Rj = np.array([[np.cos(phi[j]), np.sin(phi[j])], [-np.sin(phi[j]), np.cos(phi[j])]])
            self.nvec.append((Ri @ t, Rj @ (-t))); self.theta[e] = phi[j] - phi[i]          # vertex lifts: exact spinor gauge transform (no edge wrap)
            sgn0[e] = (spin[0] if o[0] % 2 else 1) * (spin[1] if o[1] % 2 else 1)
        self.ell = np.array(self.ell)
        # areas (Voronoi) A_i = sum l l* / 4
        self.A = np.zeros(n)
        for e, (i, j, o) in enumerate(self.keys): self.A[i] += self.ell[e] * self.lstar[e] / 4; self.A[j] += self.ell[e] * self.lstar[e] / 4
        # Z2 fix for frame lifts (flat: target holonomy 0); edge ids for z2_fix via (min,max) of key indices
        self._edges_for_fix = [(e, e) for e in range(len(self.keys))]
        par = []; tlist = []
        for keys, (a, b, c) in zip(tri_keys, self.tris):
            s = 0.0
            for k_, (x, y) in zip(keys, ((a, b), (b, c), (c, a))):
                e = kidx[k_]; s += self.theta[e] if self.keys[e][0] == x else -self.theta[e]
            par.append(int(round(s / (2 * np.pi))) % 2); tlist.append([kidx[k_] for k_ in keys])
        flips = z2_fix_edges(tlist, len(self.keys), par); self.sgn = sgn0.copy()
        for e in flips: self.sgn[e] *= -1
        self.parity_defects = int(sum(par))
        self.edges = [(self.keys[e][0], self.keys[e][1]) for e in range(len(self.keys))]

    def logdet(self, m, r=1.0):
        M, W = self.build(r); Mx = M + W + m * np.diag(np.repeat(self.A, 2))
        return float(np.linalg.slogdet(Mx)[1])


def z2_fix_edges(tri_edges, ne, par):
    """As z2_fix, with triangles given by edge-id triples."""
    owner = [[] for _ in range(ne)]
    for t, es in enumerate(tri_edges):
        for e in es: owner[e].append(t)
    adj = [[] for _ in tri_edges]
    for e, ts in enumerate(owner):
        if len(ts) == 2: adj[ts[0]].append((ts[1], e)); adj[ts[1]].append((ts[0], e))
    odd = [t for t in range(len(tri_edges)) if par[t]]; flips = set()
    while odd:
        s = odd.pop(); prev = {s: None}; q = deque([s]); oset = set(odd); tgt = None
        while q:
            t = q.popleft()
            if t in oset: tgt = t; break
            for u, e in adj[t]:
                if u not in prev: prev[u] = (t, e); q.append(u)
        odd.remove(tgt); t = tgt
        while prev[t] is not None:
            p, e = prev[t]; flips ^= {e}; t = p
    return flips


def grid_tris(L):
    """Labelled reference: L x L grid, one diagonal per square (Freudenthal), fractional unwrapped coords."""
    ids, P = [], []
    for x in range(L):
        for y in range(L):
            c = lambda a, b: ((a % L) * L + (b % L), ((a + 0.5) / L, (b + 0.5) / L))
            for tri in (((x, y), (x + 1, y), (x + 1, y + 1)), ((x, y), (x + 1, y + 1), (x, y + 1))):
                ids.append([c(*v)[0] for v in tri]); P.append([c(*v)[1] for v in tri])
    g = (np.arange(L) + 0.5) / L; u = np.array([(a, b) for a in g for b in g])
    return u, (np.array(ids), np.array(P))


def build_sparse(S, r=0.0):
    """Sparse (CSR) version of Surface.build: returns M + W."""
    import scipy.sparse as sp
    rows, cols, vals = [], [], []
    def put(i, j, B):
        for a in range(2):
            for b in range(2):
                if B[a, b] != 0: rows.append(2 * i + a); cols.append(2 * j + b); vals.append(B[a, b])
    for k, (i, j) in enumerate(S.edges):
        ls = S.lstar[k]; Uij = Uof(S.theta[k]) * S.sgn[k]; Uji = Uij.conj().T; nij, nji = S.nvec[k]
        put(i, j, 0.5 * ls * (nij[0] * S1 + nij[1] * S2) @ Uij); put(j, i, 0.5 * ls * (nji[0] * S1 + nji[1] * S2) @ Uji)
        if r:
            put(i, i, 0.5 * r * ls * np.eye(2)); put(j, j, 0.5 * r * ls * np.eye(2))
            put(i, j, -0.5 * r * ls * Uij); put(j, i, -0.5 * r * ls * Uji)
    return sp.csr_matrix((vals, (rows, cols)), shape=(2 * S.n, 2 * S.n))


def lowsv(S, r, k=40):
    import scipy.sparse as sp, scipy.sparse.linalg as sl
    a = sp.diags(np.repeat(S.A, 2) ** -0.5); H = a @ build_sparse(S, r) @ a; HH = (H.conj().T @ H).tocsc()
    w = sl.eigsh(HH, k=k, sigma=0, which='LM', return_eigenvectors=False); return np.sort(np.sqrt(np.abs(w)))

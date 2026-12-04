"""EX-GC104 (exploratory): metric couplings of the counted Dirac-Kahler sea from one discrete Hodge operator.
Cochains on k-cells of the D-cube lattice (2^D cell types per site). Metric constant in each D-cube, g_C = exp(eps c_C e).
Hodge mass matrix M: same orientation lumped (G^aa/2^(D-k) per cell per cube), different orientations constant-form
averaged (G^ab/4^(D-k) per cell pair per cube), G^ab = sqrt(det g) det[(g^-1) minor(a, b)]. Counted operator
S = M^(1/2) d M^(-1/2), expanded to second order (S1, S2 as the plan).
  Part A (D = 3, Hamiltonian, continuous time): H = S + S^+ + m Gamma; Pi = E''/sd, kappa_t = sum 2|A1|^2/|Delta|^3/sd.
  Part B (D = 4, Euclidean): D_g = S - S^+, W = -ln det(D_g + m); W'' = -tr G D'' + tr G D' G D'; Pi_E = W''/sd.
Bloch route: flat H(p)^2 = (phat^2 + m^2) 1, so projectors and propagators are closed form.
Plan: spec/EX-GC104_plan.md. Our construction; not LaViolette's Model G and not Chain Theory.
  python src/exgc104.py checks | dev | runA | runB
"""
import os
for k in ('OMP_NUM_THREADS', 'OPENBLAS_NUM_THREADS', 'MKL_NUM_THREADS'):
    os.environ[k] = '1'
import json, platform, sys, time, itertools
from functools import lru_cache
from multiprocessing import Pool
from pathlib import Path
import numpy as np, scipy, sympy as sp
from scipy.linalg import expm
ROOT = Path(__file__).resolve().parents[1]; OUT = ROOT / 'results/EX-GC104'
MS = (0.2, 0.5); JS = (0, 1, 2, 3); WFR = (0.01, 0.02, 0.04)
DIRS = {'100': (1, 0, 0), '110': (1, 1, 0), '111': (1, 1, 1), '123': (1, 2, 3)}
CHUNK = 1 << 13


def meta():
    return dict(platform=platform.platform(), python=platform.python_version(), numpy=np.__version__, scipy=scipy.__version__)


# ---------------- lattice structure ----------------
@lru_cache(None)
def lat(D):
    taus = list(itertools.product((0, 1), repeat=D)); n = len(taus); TI = {t: i for i, t in enumerate(taus)}
    deg = np.array([sum(t) for t in taus])
    ups = []                                                     # (upper, lower, dir, sign)
    for t in taus:
        for i in range(D):
            if t[i]: continue
            u = list(t); u[i] = 1; ups.append((TI[tuple(u)], TI[t], i, (-1) ** sum(t[:i])))
    cells = [np.array([s for s in itertools.product((0, 1), repeat=D) if all(s[i] == 0 for i in range(D) if t[i])]) for t in taus]
    orient = [tuple(i for i in range(D) if t[i]) for t in taus]
    return dict(D=D, n=n, taus=taus, deg=deg, ups=ups, cells=cells, orient=orient, Gam=np.diag((-1.0) ** deg))


def pgrid(L, D, lo, hi):
    idx = np.arange(lo, hi); out = np.empty((hi - lo, D))
    for i in range(D - 1, -1, -1):
        out[:, i] = 2 * np.pi * (idx % L) / L; idx = idx // L
    return out


def dmat(S, p):
    d = np.zeros((len(p), S['n'], S['n']), complex)
    for u, l, i, s in S['ups']: d[:, u, l] = s * (np.exp(1j * p[:, i]) - 1)
    return d


def adj(X):
    return np.conj(np.swapaxes(X, -1, -2))


# ---------------- Hodge factors ----------------
def gfactors(S, e):
    """First and second (eps^2 coefficient) derivatives of G^ab(exp(eps e)) at eps = 0, for same-degree pairs."""
    D = S['D']; eps = sp.Symbol('eps'); E = sp.Matrix(D, D, lambda i, j: sp.nsimplify(e[i][j]) if isinstance(e[i][j], (int,)) else e[i][j])
    ginv = sp.eye(D) - eps * E + eps ** 2 * E * E / 2; tr = E.trace(); sq = 1 + eps * tr / 2 + eps ** 2 * tr ** 2 / 8
    n = S['n']; G1 = np.zeros((n, n)); G2 = np.zeros((n, n))
    for a in range(n):
        for b in range(n):
            if S['deg'][a] != S['deg'][b]: continue
            I, J = S['orient'][a], S['orient'][b]
            minor = ginv.extract(list(I), list(J)).det() if I else sp.Integer(1)
            ser = sp.expand(sp.series(sq * minor, eps, 0, 3).removeO())
            G1[a, b] = float(ser.coeff(eps, 1)); G2[a, b] = float(ser.coeff(eps, 2))
    return G1, G2


def gexact(S, g):
    """G^ab for a constant metric g (numeric), same-degree pairs."""
    n = S['n']; gi = np.linalg.inv(g); sq = np.sqrt(np.linalg.det(g)); G = np.zeros((n, n))
    for a in range(n):
        for b in range(n):
            if S['deg'][a] != S['deg'][b]: continue
            I, J = S['orient'][a], S['orient'][b]
            G[a, b] = sq * (np.linalg.det(gi[np.ix_(I, J)]) if I else 1.0)
    return G


def Bop(S, p, t, Gm):
    """Bloch matrix of the cube-sum mass operator with per-pair factors Gm, profile e^{i t.(y+h)}: maps p -> p + t."""
    D, n = S['D'], S['n']; h = 0.5 * np.ones(D); B = np.zeros((len(p), n, n), complex)
    f = []; g = []
    for a in range(n):
        s = S['cells'][a]; f.append(np.exp(1j * (h - s) @ t)[None, :] * np.exp(-1j * p @ s.T)); g.append(np.exp(1j * p @ s.T))
    for a in range(n):
        k = S['deg'][a]
        for b in range(n):
            if S['deg'][b] != k or Gm[a, b] == 0: continue
            if a == b:
                B[:, a, a] = Gm[a, a] / 2 ** (D - k) * np.exp(1j * (h - S['cells'][a]) @ t).sum()
            else:
                B[:, a, b] = Gm[a, b] / 4 ** (D - k) * f[a].sum(1) * g[b].sum(1)
    return B


# ---------------- vertices ----------------
def tr2(A, B):
    """sum over the batch of tr(A B)."""
    return np.dot(np.ascontiguousarray(A).reshape(-1), np.ascontiguousarray(np.swapaxes(B, -1, -2)).reshape(-1))


def T(B):
    return np.ascontiguousarray(np.swapaxes(B, -1, -2))


def tr2t(A, BT):
    """tr(A B) with BT the precomputed transpose of B."""
    return np.dot(A.reshape(-1), BT.reshape(-1))


def first(S, p, q, G1, zero):
    """First-order pieces per transfer t: S'^t(p) (p -> p+t) and S'^{-t}(p+t) (p+t -> p)."""
    f1 = 1.0 if zero else 0.5; d0 = dmat(S, p); out = {}
    for t in ([np.zeros_like(q)] if zero else [q, -q]):
        pt = p + t; dt = dmat(S, pt); Bt = f1 * Bop(S, p, t, G1); Bb = f1 * Bop(S, pt, -t, G1)
        out[tuple(t)] = (0.5 * (Bt @ d0 - dt @ Bt), 0.5 * (Bb @ dt - d0 @ Bb), Bt, Bb, dt)
    return d0, out


def second(S, p, q, G1, G2, zero):
    """Zero-transfer S''(p) = 2 S2."""
    d0, fo = first(S, p, q, G1, zero); M2 = (1.0 if zero else 0.5) * Bop(S, p, np.zeros_like(q), G2); M11 = 0; M1dM1 = 0
    for t, (_, _, Bt, Bb, dt) in fo.items():
        M11 = M11 + Bb @ Bt; M1dM1 = M1dM1 + Bb @ dt @ Bt
    return 2 * ((0.5 * M2 - M11 / 8) @ d0 + d0 @ (-0.5 * M2 + 3 * M11 / 8) - M1dM1 / 4)


@lru_cache(None)
def _gf(D, key):
    return gfactors(lat(D), [list(r) for r in key])


def gf(D, e):
    return _gf(D, tuple(tuple(round(float(v), 15) for v in r) for r in e))


def phat2(p):
    return (4 * np.sin(p / 2) ** 2).sum(1)


def pairs(n):
    return [(a, a) for a in range(n)] + [(a, b) for a in range(n) for b in range(a + 1, n)]


# ---------------- Part A: Hamiltonian response ----------------
def respA(m, L, q, es, oms=(), pole=False):
    """Bilinear response matrices Pi_AB, kappa_AB (and dynamic E''(omega)_AB) for tensors es."""
    S = lat(3); q = np.asarray(q, float); zero = not np.any(q); N = L ** 3; nt = len(es); I8 = np.eye(8)
    G = [gf(3, e) for e in es]; Gs = {(a, b): gf(3, np.array(es[a]) + np.array(es[b])) for a, b in pairs(nt) if a != b}
    A2 = np.zeros((nt, nt)); stat = np.zeros((nt, nt)); kt = np.zeros((nt, nt)); dyn = np.zeros((len(oms), nt, nt)); gs, Ds = [], []
    for lo in range(0, N, CHUNK):
        p = pgrid(L, 3, lo, min(N, lo + CHUNK)); d0 = dmat(S, p)
        H0 = d0 + adj(d0) + m * S['Gam']; E0 = np.sqrt(phat2(p) + m * m); Pm = 0.5 * (I8 - H0 / E0[:, None, None])
        c2 = {}
        for a in range(nt):
            X = second(S, p, q, *G[a], zero); c2[(a, a)] = np.real(tr2(Pm, X + adj(X)))
        for (a, b), Gab in Gs.items():
            X = second(S, p, q, *Gab, zero); c2[(a, b)] = 0.5 * (np.real(tr2(Pm, X + adj(X))) - c2[(a, a)] - c2[(b, b)])
        for (a, b), v in c2.items(): A2[a, b] += v; A2[b, a] = A2[a, b]
        fo = [first(S, p, q, G[a][0], zero)[1] for a in range(nt)]
        for t in fo[0]:
            tv = np.array(t); dt = fo[0][t][4]; H0t = dt + adj(dt) + m * S['Gam']; Et = np.sqrt(phat2(p + tv) + m * m)
            Pp = 0.5 * (I8 + H0t / Et[:, None, None]); Dl = E0 + Et
            H1 = [fo[a][t][0] + adj(fo[a][t][1]) for a in range(nt)]; Y = [Pp @ H1[a] @ Pm for a in range(nt)]
            for a, b in pairs(nt):
                g = np.real((Y[a] * np.conj(H1[b])).sum((1, 2)))          # tr[Pp H1a Pm H1b^+]
                for (x, y) in ({(a, b), (b, a)}):
                    stat[x, y] += -2 * (g / Dl).sum(); kt[x, y] += 2 * (g / Dl ** 3).sum()
                    for i, w in enumerate(oms): dyn[i, x, y] += -2 * (g * Dl / (Dl ** 2 - w ** 2)).sum()
                if pole and a == b == 0: gs.append(g); Ds.append(Dl)
    sd = N if zero else N / 2
    out = dict(Pi=((A2 + stat) / sd).tolist(), kappa_t=(kt / sd).tolist(), Epp_dyn=[((A2 + v) / sd).tolist() for v in dyn])
    if pole: out['g'] = np.concatenate(gs) / sd; out['Delta'] = np.concatenate(Ds)
    return out


# ---------------- Part B: Euclidean response ----------------
def respB(m, L, q, es):
    """Bilinear Euclidean response Pi_AB = W''_AB/sd for tensors es."""
    S = lat(4); q = np.asarray(q, float); zero = not np.any(q); N = L ** 4; nt = len(es); I = np.eye(16)
    G = [gf(4, e) for e in es]; Gs = {(a, b): gf(4, np.array(es[a]) + np.array(es[b])) for a, b in pairs(nt) if a != b}
    tot = np.zeros((nt, nt), complex)
    for lo in range(0, N, CHUNK):
        p = pgrid(L, 4, lo, min(N, lo + CHUNK)); d0 = dmat(S, p); Gp = (m * I - (d0 - adj(d0))) / (phat2(p) + m * m)[:, None, None]
        c2 = {}
        for a in range(nt):
            X = second(S, p, q, *G[a], zero); c2[(a, a)] = -tr2(Gp, X - adj(X))
        for (a, b), Gab in Gs.items():
            X = second(S, p, q, *Gab, zero); c2[(a, b)] = 0.5 * (-tr2(Gp, X - adj(X)) - c2[(a, a)] - c2[(b, b)])
        for (a, b), v in c2.items(): tot[a, b] += v; tot[b, a] = tot[a, b] if a != b else tot[a, b]
        fo = [first(S, p, q, G[a][0], zero)[1] for a in range(nt)]
        for t in fo[0]:
            tv = np.array(t); dt = fo[0][t][4]; Gt = (m * I - (dt - adj(dt))) / (phat2(p + tv) + m * m)[:, None, None]
            Dp = [fo[a][t][0] - adj(fo[a][t][1]) for a in range(nt)]; Db = [fo[a][t][1] - adj(fo[a][t][0]) for a in range(nt)]
            GD = [Gt @ Dp[a] for a in range(nt)]; GB = [Gp @ Db[a] for a in range(nt)]
            for a, b in pairs(nt):
                v = 0.5 * (tr2(GB[a], GD[b]) + tr2(GB[b], GD[a]))
                tot[a, b] += v
                if a != b: tot[b, a] += v
    sd = N if zero else N / 2
    return dict(Pi=(tot.real / sd).tolist(), imag=float(np.abs(tot.imag).max() / sd))


# ---------------- Part B, fast route (bilinear, shared phases; checked against respB) ----------------
@lru_cache(None)
def _wmask(D):
    S = lat(D); n = S['n']; W = np.zeros((n, n))
    for a in range(n):
        for b in range(n):
            if a != b and S['deg'][a] == S['deg'][b]: W[a, b] = 1.0 / 4 ** (D - S['deg'][a])
    return W


def phases(S, p, t):
    """PH with Bop(S, p, t, G) = PH * G (same-degree pairs)."""
    D, n = S['D'], S['n']; h = 0.5 * np.ones(D); f = np.empty((len(p), n), complex); g = np.empty((len(p), n), complex); dg = np.empty(n, complex)
    for a in range(n):
        sc = S['cells'][a]; ph = np.exp(1j * (h - sc) @ t); f[:, a] = np.exp(-1j * p @ sc.T) @ ph; g[:, a] = np.exp(1j * p @ sc.T).sum(1)
        dg[a] = ph.sum() / 2 ** (D - S['deg'][a])
    PH = f[:, :, None] * g[:, None, :] * _wmask(D)[None]; PH[:, np.arange(n), np.arange(n)] = dg
    return PH


def respB2(m, L, q, es):
    S = lat(4); q = np.asarray(q, float); zero = not np.any(q); N = L ** 4; nt = len(es); I = np.eye(16)
    f1 = 1.0 if zero else 0.5; G1 = [gf(4, e)[0] for e in es]; G2 = [gf(4, e)[1] for e in es]
    G2ab = {(a, b): (G2[a] if a == b else 0.5 * (gf(4, np.array(es[a]) + np.array(es[b]))[1] - G2[a] - G2[b])) for a, b in pairs(nt)}
    tot = np.zeros((nt, nt), complex); ts = [np.zeros(4)] if zero else [q, -q]
    for lo in range(0, N, CHUNK):
        p = pgrid(L, 4, lo, min(N, lo + CHUNK)); d0 = dmat(S, p); G1p = (m * I - (d0 - adj(d0))) / (phat2(p) + m * m)[:, None, None]
        Gams = [G1p, adj(G1p)]; Qs = [-(d0 @ g) / 8 + 3 * (g @ d0) / 8 for g in Gams]; Rs = [0.5 * (d0 @ g) - 0.5 * (g @ d0) for g in Gams]
        PH0 = phases(S, p, np.zeros(4)); trS = {k: [0j, 0j] for k in pairs(nt)}
        for k in pairs(nt):
            M2 = (1.0 if zero else 0.5) * PH0 * G2ab[k]
            for i in range(2): trS[k][i] += tr2(Rs[i], M2)
        for t in ts:
            pt = p + t; dt = dmat(S, pt); Gt = (m * I - (dt - adj(dt))) / (phat2(pt) + m * m)[:, None, None]
            PHt = phases(S, p, t); PHb = phases(S, pt, -t)
            Bt = [f1 * PHt * G1[a] for a in range(nt)]; Bb = [f1 * PHb * G1[a] for a in range(nt)]; dBt = [dt @ x for x in Bt]
            S1 = [0.5 * (Bt[a] @ d0 - dBt[a]) for a in range(nt)]; Sb = [0.5 * (Bb[a] @ dt - d0 @ Bb[a]) for a in range(nt)]
            X = [G1p @ (Sb[a] - adj(S1[a])) for a in range(nt)]; Y = [Gt @ (S1[a] - adj(Sb[a])) for a in range(nt)]
            UQ = [[Qs[i] @ Bb[a] for a in range(nt)] for i in range(2)]; UG = [[Gams[i] @ Bb[a] for a in range(nt)] for i in range(2)]
            YT = [T(y) for y in Y]; BtT = [T(x) for x in Bt]; dBtT = [T(x) for x in dBt]
            for a, b in pairs(nt):
                v = tr2t(X[a], YT[b]) if a == b else 0.5 * (tr2t(X[a], YT[b]) + tr2t(X[b], YT[a]))
                tot[a, b] += v
                for i in range(2):
                    trS[(a, b)][i] += 0.5 * (tr2t(UQ[i][a], BtT[b]) + tr2t(UQ[i][b], BtT[a])) - 0.125 * (tr2t(UG[i][a], dBtT[b]) + tr2t(UG[i][b], dBtT[a]))
        for k, (s1, s2) in trS.items(): tot[k] += -2 * (s1 - np.conj(s2))
    for a, b in pairs(nt):
        if a != b: tot[b, a] = tot[a, b]
    sd = N if zero else N / 2
    return dict(Pi=(tot.real / sd).tolist(), imag=float(np.abs(tot.imag).max() / sd))


# ---------------- tensors ----------------
def tt_basis(nvec, D):
    n = np.array(nvec, float); n /= np.linalg.norm(n); a = np.array([0, 0, 1.0]) if abs(n[2]) < 0.9 else np.array([1.0, 0, 0])
    u = np.cross(n, a); u /= np.linalg.norm(u); v = np.cross(n, u)
    ep = (np.outer(u, u) - np.outer(v, v)) / np.sqrt(2); ex = (np.outer(u, v) + np.outer(v, u)) / np.sqrt(2)
    lon = (np.outer(n, u) + np.outer(u, n)) / np.sqrt(2); ll = np.outer(n, n)
    def emb(x):
        X = np.zeros((D, D)); X[:3, :3] = x; return X
    return {k: emb(x) for k, x in dict(p=ep, x=ex, s=ep + ex, d=ep - ex, lt=lon, ll=ll).items()}


def tolist(X):
    return [[float(v) for v in r] for r in X]


# ---------------- checks (C1) ----------------
def exact_uniform(D, m, L, g):
    """Exact energy (D = 3) or W (D = 4) for a uniform metric g, exact matrix square roots."""
    S = lat(D); N = L ** D; tot = 0.0; G = gexact(S, g)
    for lo in range(0, N, CHUNK):
        p = pgrid(L, D, lo, min(N, lo + CHUNK)); d = dmat(S, p); B = Bop(S, p, np.zeros(D), G)
        w, V = np.linalg.eigh(B); Mh = V @ (np.sqrt(w)[:, :, None] * adj(V)); Mmh = V @ ((1 / np.sqrt(w))[:, :, None] * adj(V))
        Sg = Mh @ d @ Mmh
        if D == 3:
            ev = np.linalg.eigvalsh(Sg + adj(Sg) + m * S['Gam']); tot += ev[ev < 0].sum()
        else:
            sgn, ld = np.linalg.slogdet(Sg - adj(Sg) + m * np.eye(S['n'])); tot += -ld.sum()
    return tot


def checks():
    out = {}
    for D in (3, 4):
        S = lat(D); p = pgrid(4, D, 0, 4 ** D); d = dmat(S, p)
        out[f'D{D}_d2'] = float(np.abs(d @ d).max())
        lap = d @ adj(d) + adj(d) @ d; out[f'D{D}_laplacian'] = float(np.abs(lap - phat2(p)[:, None, None] * np.eye(S['n'])).max())
        out[f'D{D}_flatM'] = float(np.abs(Bop(S, p, np.zeros(D), np.eye(S['n'])) - np.eye(S['n'])).max())
        G1, G2 = gfactors(S, tt_basis((1, 1, 0), D)['x'])
        for q in (np.zeros(D), 2 * np.pi * np.array((1, 2, 0, 1)[:D]) / 4):
            zero = not np.any(q); Spp = second(S, p, q, G1, G2, zero)
            H = Spp + adj(Spp); out[f'D{D}_herm_q{int(zero)}'] = float(np.abs(H - adj(H)).max())
    # C1c: perturbative uniform Pi vs finite difference of the exact energy
    hh = 1e-3
    for D, Lc in ((3, 8), (4, 6)):
        for nm, e in (('p', tt_basis((1, 0, 0), D)['p']), ('x', tt_basis((1, 1, 1), D)['x']), ('N', np.diag([-2.0, -2, -2, 2]) if D == 4 else None)):
            if e is None: continue
            m = 0.3; Ev = {k: exact_uniform(D, m, Lc, expm(k * hh * e)) for k in (-2, -1, 0, 1, 2)}
            fd = (-Ev[2] + 16 * Ev[1] - 30 * Ev[0] + 16 * Ev[-1] - Ev[-2]) / (12 * hh ** 2) / Lc ** D
            pert = (respA(m, Lc, np.zeros(3), [tolist(e)]) if D == 3 else respB(m, Lc, np.zeros(4), [tolist(e)]))['Pi'][0][0]
            out[f'C1c_D{D}_{nm}'] = dict(fd=fd, pert=pert, rel=abs(fd / pert - 1))
    return out


def dev():
    t0 = time.process_time(); print(json.dumps(checks(), indent=1)); print('cpu', time.process_time() - t0, flush=True)




# ---------------- invariants (Part B time direction and uniform) ----------------
INV = dict(xx=np.diag([1.0, 0, 0, 0]), xxyy=np.diag([1.0, 1, 0, 0]), xy=np.array([[0, 1.0, 0, 0], [1, 0, 0, 0], [0, 0, 0, 0], [0, 0, 0, 0]]))


def from_inv(Q, e, f):
    """Bilinear form a sum e_ii f_ii + b sum_{i!=j} e_ii f_jj + c sum_{i!=j} e_ij f_ij from Q(xx) = a, Q(xxyy) = 2a + 2b, Q(xy) = 2c."""
    a = Q['xx']; b = (Q['xxyy'] - 2 * a) / 2; c = Q['xy'] / 2; e = np.asarray(e)[:3, :3]; f = np.asarray(f)[:3, :3]
    de, df = np.diag(e), np.diag(f); off = ~np.eye(3, dtype=bool)
    return a * (de * df).sum() + b * (np.outer(de, df)[off]).sum() + c * (e * f)[off].sum()


# ---------------- drivers ----------------
def qvec(L, n, j, D):
    v = np.zeros(D); v[:3] = 2 * np.pi * j * np.array(n, float) / L; return v


def jobA(args):
    m, L, dn, j = args; t0 = time.process_time(); B = tt_basis(DIRS[dn], 3); q = qvec(L, DIRS[dn], j, 3); oms = [f * 2 * m for f in WFR]
    r = respA(m, L, q, [tolist(B['p']), tolist(B['x'])], oms=oms)
    lon = {k: respA(m, L, q, [tolist(B[k])])['Pi'][0][0] for k in ('lt', 'll')} if j <= 1 else {}
    out = dict(part='A', m=m, L=L, dir=dn, j=j, q=q.tolist(), k2=float(q @ q), Pi=r['Pi'], kappa_t=r['kappa_t'], omegas=oms, Epp_dyn=r['Epp_dyn'], Pi_lon=lon)
    if dn == '100' and j == 1:
        for k in ('p', 'x'):
            rr = respA(m, L, q, [tolist(B[k])], pole=True); keep = rr['g'] > 1e-14 * rr['g'].max(); g, Dl = rr['g'][keep], rr['Delta'][keep]
            u, inv = np.unique(np.round(Dl, 11), return_inverse=True)        # g summed over equal Delta: exact for D_R(omega)
            out[f'pole_{k}'] = dict(Delta_unique=(np.bincount(inv, weights=Dl) / np.bincount(inv)).tolist(), g_summed=np.bincount(inv, weights=g).tolist())
    out.update(cpu_s=time.process_time() - t0, meta=meta()); return out


def jobB(args):
    m, L, kind, key, j = args; t0 = time.process_time()
    if kind == 'inv':                                   # q along time (j >= 1) or uniform (j = 0)
        q = np.zeros(4); q[3] = 2 * np.pi * j / L; r = respB2(m, L, q, [tolist(INV[key])]); res = dict(Pi=r['Pi'][0][0], imag=r['imag'])
    elif kind == 'lapse':
        q = qvec(L, (1, 0, 0), j, 4); r = respB2(m, L, q, [np.diag([-2.0, -2, -2, 2]).tolist()]); res = dict(Pi=r['Pi'][0][0], imag=r['imag'])
    else:
        Bt = tt_basis(DIRS[key], 4); q = qvec(L, DIRS[key], j, 4); r = respB2(m, L, q, [tolist(Bt['p']), tolist(Bt['x'])]); res = dict(Pi=r['Pi'], imag=r['imag'])
    return dict(part='B', m=m, L=L, kind=kind, key=key, j=j, q=q.tolist(), k2=float(q @ q), **res, cpu_s=time.process_time() - t0, meta=meta())


def name(r):
    return (f"A_m{r['m']:g}_L{r['L']}_{r['dir']}_j{r['j']}" if r['part'] == 'A' else f"B_m{r['m']:g}_L{r['L']}_{r['kind']}_{r['key']}_j{r['j']}") + '.json'


def jobsA(LS):
    return [(m, L, dn, j) for L in LS for m in MS for dn in DIRS for j in JS]


def jobsB(LS):
    J = []
    for L in LS:
        for m in MS:
            J += [(m, L, 'inv', k, j) for k in INV for j in JS] + [(m, L, 'lapse', 'x', j) for j in JS]
            J += [(m, L, 'sp', dn, j) for dn in ('110', '111', '123') for j in (1, 2, 3)]
    return J


def run(part, LS, stop_h=1.8):
    REC = OUT / 'records'; REC.mkdir(parents=True, exist_ok=True)
    jobs = jobsA(LS) if part == 'A' else jobsB(LS); fn = jobA if part == 'A' else jobB
    todo = [a for a in jobs if not (REC / name(dict(part=part, m=a[0], L=a[1], dir=a[2], j=a[3]) if part == 'A' else dict(part=part, m=a[0], L=a[1], kind=a[2], key=a[3], j=a[4]))).exists()]
    todo.sort(key=lambda a: -a[1]); used = sum(json.loads(p.read_text())['cpu_s'] for p in REC.glob('*.json')) / 3600
    print('todo', len(todo), 'used', used, flush=True)
    with Pool(int(os.environ.get('MODELG_WORKERS', 2))) as pool:
        for r in pool.imap_unordered(fn, todo):
            (REC / name(r)).write_text(json.dumps(r) + '\n'); used += r['cpu_s'] / 3600
            print(name(r), 'cpu %.0f used %.3f' % (r['cpu_s'], used), flush=True)
            if used > stop_h: print('STOP: in-run cap reached', flush=True); pool.terminate(); break


def devrun():
    """Development (discarded): Part A L = 16, Part B L = 12, m = 0.5."""
    m = 0.5
    for dn in DIRS:
        rs = [jobA((m, 16, dn, j)) for j in JS]; Pi0 = np.array(rs[0]['Pi']); kap = np.array(rs[0]['kappa_t'])
        k2 = np.array([r['k2'] for r in rs[1:]]); P = np.array([np.array(r['Pi']) - Pi0 for r in rs[1:]])
        A = np.stack([k2, k2 ** 2], 1); K = np.array([[np.linalg.lstsq(A, P[:, a, b], rcond=None)[0][0] for b in range(2)] for a in range(2)])
        c2 = scipy.linalg.eigh(K, kap, eigvals_only=True); print('A', dn, 'K', K.round(4).tolist(), 'kap0', kap.round(5).tolist(), 'c', np.sqrt(c2).round(3), flush=True)


if __name__ == '__main__':
    a = sys.argv[1]
    if a in ('checks', 'dev'): dev() if a == 'checks' else devrun()
    elif a == 'runA': run('A', tuple(int(x) for x in sys.argv[2].split(',')))
    elif a == 'runB': run('B', tuple(int(x) for x in sys.argv[2].split(',')), float(sys.argv[3]) if len(sys.argv) > 3 else 1.8)


def exact_realspace(D, m, L, e, n, j, h=1e-3):
    """C1g: exact real-space energy (D = 3) or W (D = 4) for a plane-wave metric exp(eps cos(q.(y+1/2)) e), 5-point second
    difference in eps, per-site normalised as the response (sd = L^D/2 for j > 0)."""
    S = lat(D); nn = S['n']; sites = list(itertools.product(range(L), repeat=D)); SI = {x: i for i, x in enumerate(sites)}
    idx = lambda x, a: SI[tuple(v % L for v in x)] * nn + a; dim = len(sites) * nn
    dm = np.zeros((dim, dim))
    for x in sites:
        for u, l, i, s in S['ups']:
            xp = list(x); xp[i] += 1; dm[idx(x, u), idx(xp, l)] += s; dm[idx(x, u), idx(x, l)] -= s
    q = np.zeros(D); q[:3] = 2 * np.pi * j * np.array(n, float) / L

    def energy(eps):
        M = np.zeros((dim, dim))
        for y in sites:
            c = np.cos(q @ (np.array(y) + 0.5)); G = gexact(S, expm(eps * c * np.asarray(e)))
            for a in range(nn):
                k = S['deg'][a]
                for s1 in S['cells'][a]:
                    I = idx(np.array(y) + s1, a); M[I, I] += G[a, a] / 2 ** (D - k)
                    for b in range(nn):
                        if b == a or S['deg'][b] != k or G[a, b] == 0: continue
                        for s2 in S['cells'][b]: M[I, idx(np.array(y) + s2, b)] += G[a, b] / 4 ** (D - k)
        w, V = np.linalg.eigh(M); Sg = (V * np.sqrt(w)) @ V.T @ dm @ (V / np.sqrt(w)) @ V.T
        if D == 3:
            Gm = np.kron(np.eye(len(sites)), S['Gam']); ev = np.linalg.eigvalsh(Sg + Sg.T + m * Gm); return ev[ev < 0].sum()
        return -np.linalg.slogdet(Sg - Sg.T + m * np.eye(dim))[1]
    Ev = {k: energy(k * h) for k in (-2, -1, 0, 1, 2)}
    return (-Ev[2] + 16 * Ev[1] - 30 * Ev[0] + 16 * Ev[-1] - Ev[-2]) / (12 * h * h) / (L ** D / (2 if j else 1))

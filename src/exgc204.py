"""EX-GC204: the cell-volume weight of a photon-like field (one angle per link) on a periodic 4D Poisson-Delaunay network, from counting states.
Weights: V = Voronoi cell volume, w1 = dual volume / link length, w2 = dual area / triangle area.  L0 = d0^T w1 d0, K = d1^T w2 d1.  All Gaussian constants (2 pi, charge) are kept apart.
python src/exgc204.py identity | flux | flip | sphere"""
import os
for _k in ('OMP_NUM_THREADS', 'OPENBLAS_NUM_THREADS'): os.environ.setdefault(_k, '1')
import itertools, json, math, sys
from pathlib import Path
import numpy as np, scipy.linalg as sl
from scipy.spatial import ConvexHull, Delaunay
OUT = Path(__file__).resolve().parents[1] / 'results/EX-GC204'; d = 4


def delaunay(X, L, margin=2.6):
    """simplices as (vertex ids, integer image offsets), one representative per periodic class"""
    sh = np.array(list(itertools.product((-1, 0, 1), repeat=d))); P = (X[None] + sh[:, None] * L).reshape(-1, d); ids = np.tile(np.arange(len(X)), len(sh)); im = np.repeat(sh, len(X), 0)
    k = np.all((P > -margin) & (P < L + margin), 1); P, ids, im = P[k], ids[k], im[k]; S = Delaunay(P, qhull_options='Qbb Qc Qz Q12').simplices
    I, O = ids[S], im[S]; o = np.argsort(I * 81 + (O + 1) @ [27, 9, 3, 1], axis=1); I = np.take_along_axis(I, o, 1); O = np.take_along_axis(O, o[..., None], 1)
    rep = np.all(O[:, 0] == 0, 1); return I[rep], O[rep]                      # lowest vertex in the home box


class Net:
    def __init__(s, X, L):
        s.L = L; s.N = len(X); I, O = delaunay(X, L); s.I, s.O = I, O; Y = X[I] + O * L; s.n4 = len(I)
        assert abs(np.abs(np.linalg.det(Y[:, 1:] - Y[:, :1])).sum() / 24 - L ** 4) < 1e-7 * L ** 4, 'simplices do not tile the box'
        cc = {}                                                                 # circumcentres of all faces of each simplex
        for k in range(1, 6):
            for f in itertools.combinations(range(5), k):
                A = Y[:, list(f)]; E = A[:, 1:] - A[:, :1]
                cc[f] = A[:, 0] if k == 1 else A[:, 0] + np.einsum('ti,tij->tj', np.linalg.solve(np.einsum('tij,tkj->tik', E, E), .5 * (E ** 2).sum(2)[..., None])[..., 0], E)
        def step(f, g):                                                         # signed distance from centre of f to centre of g = f + one vertex
            v = next(iter(set(g) - set(f))); u = cc[g] - cc[f]; h = np.linalg.norm(u, axis=1); F = Y[:, list(f)]; q = Y[:, v] - F[:, 0]
            if len(f) > 1: E = F[:, 1:] - F[:, :1]; q = q - np.einsum('ti,tij->tj', np.linalg.solve(np.einsum('tij,tkj->tik', E, E), np.einsum('tij,tj->ti', E, q)[..., None])[..., 0], E)
            return np.where((u * q).sum(1) >= 0, h, -h)
        up = lambda f: [tuple(sorted(f + (v,))) for v in range(5) if v not in f]
        def dual(f): return np.ones(s.n4) if len(f) == 5 else sum(step(f, g) * dual(g) for g in up(f))
        s.V = np.zeros(s.N)
        for v in range(5): np.add.at(s.V, I[:, v], dual((v,)) / 24)
        def faces(k):
            fs = list(itertools.combinations(range(5), k)); key = np.concatenate([np.hstack([I[:, list(f)], (O[:, list(f)] - O[:, [f[0]]]).reshape(s.n4, -1)]) for f in fs]); w = np.concatenate([dual(f) for f in fs]) / math.factorial(5 - k)
            U, first, inv = np.unique(key, axis=0, return_index=True, return_inverse=True); inv = inv.ravel(); P = np.concatenate([Y[:, list(f)] for f in fs])[first]; return U, np.bincount(inv, w), P
        U1, D1, P1 = faces(2); U2, D2, P2 = faces(3); s.link = U1[:, :2]; s.wind = U1[:, 2 + d:]; s.l = np.linalg.norm(P1[:, 1] - P1[:, 0], axis=1); a, b = P2[:, 1] - P2[:, 0], P2[:, 2] - P2[:, 0]
        s.area = .5 * np.sqrt((a * a).sum(1) * (b * b).sum(1) - (a * b).sum(1) ** 2); s.D1, s.D2 = D1, D2; s.w1 = D1 / s.l; s.w2 = D2 / s.area; s.dx = P1[:, 1] - P1[:, 0]; s.n1, s.n2 = len(U1), len(U2)
        ix = {tuple(r): i for i, r in enumerate(np.hstack([U1[:, :2], U1[:, 2 + d:]]).tolist())}; o0, oa, ob = U2[:, 3:7], U2[:, 7:11], U2[:, 11:15]
        g = lambda p, q, r: np.array([ix[(i, j, *m)] for i, j, m in zip(U2[:, p].tolist(), U2[:, q].tolist(), r.tolist())]); s.t = np.stack([g(0, 1, oa), g(1, 2, ob - oa), g(0, 2, ob)], 1); s.sg = np.array([1., 1., -1.])

    def K(s):
        K = np.zeros((s.n1, s.n1))
        for p in range(3):
            for q in range(3): np.add.at(K, (s.t[:, p], s.t[:, q]), s.w2 * s.sg[p] * s.sg[q])
        return K

    def L0(s):
        A = np.zeros((s.N, s.N)); i, j = s.link.T; np.add.at(A, (i, j), -s.w1); np.add.at(A, (j, i), -s.w1); A[np.diag_indices(s.N)] -= A.sum(1); return A

    def tree(s):
        """links of a spanning tree plus four links whose loops generate the four ways round the box: these angles are set by local rotations and holonomies"""
        pos = {0: np.zeros(d, int)}; nb = [[] for _ in range(s.N)]; T = []
        for e, (i, j) in enumerate(s.link): nb[i].append((j, e, s.wind[e])); nb[j].append((i, e, -s.wind[e]))
        st = [0]
        for v in st:
            for u, e, m in nb[v]:
                if u not in pos: pos[u] = pos[v] + m; T.append(e); st.append(u)
        p = np.array([pos[i] for i in range(s.N)]); loop = s.wind + p[s.link[:, 0]] - p[s.link[:, 1]]; g = [int(np.flatnonzero((np.abs(loop) == np.eye(d, dtype=int)[a]).all(1))[0]) for a in range(d)]; return np.array(T + g)

    def logs(s):
        """ln Z_angle (Gaussian part), ln Z_metric and ln Z_flux without constants"""
        c = np.setdiff1d(np.arange(s.n1), s.tree()); la = -np.log(np.diag(np.linalg.cholesky(s.K()[np.ix_(c, c)]))).sum(); G = np.einsum('e,ea,eb->ab', s.w1, s.dx, s.dx) / s.L ** 2
        return dict(angle=la, metric=la + .5 * np.log(s.w1).sum() - .5 * np.log(s.V).sum() + .5 * np.log(s.V.sum()) - .5 * np.linalg.slogdet(G)[1], flux=la + .5 * np.log(s.w2).sum())


def points(L, seed): r = np.random.default_rng([204, seed]); return r.random((r.poisson(L ** 4), 4)) * L


def identity():
    o = []
    for L, sd in ((3.5, 1), (3.5, 2), (4., 3)):
        s = Net(points(L, sd), L); r1 = 1 / np.sqrt(s.w1); K = s.K(); ev = sl.eigvalsh(K * r1[:, None] * r1, check_finite=False); r0 = 1 / np.sqrt(s.V); e0 = np.linalg.eigvalsh(s.L0() * r0[:, None] * r0); nz = s.N - 1 + 4
        direct = .5 * np.log(e0[1:]).sum() - .5 * np.log(ev[nz:]).sum(); G = np.einsum('e,ea,eb->ab', s.w1, s.dx, s.dx); q = s.logs()
        o.append(dict(L=L, seed=sd, N0=s.N, N1=s.n1, N2=s.n2, N4=s.n4, euler_links=s.n1 - 3 * s.N - s.n4 / 2, euler_tri=s.n2 - 2 * s.N - 2 * s.n4, volume_error=float(abs(s.V.sum() - L ** 4)), harmonic_error=float(np.abs(G - np.eye(4) * L ** 4).max()), zero_modes=[float(ev[nz - 1]), float(ev[nz])], direct=float(direct), counted=float(q['metric']), diff=float(direct - q['metric']), angle=float(q['angle']), half_sum_ln_w1=float(.5 * np.log(s.w1).sum()), half_sum_ln_V=float(.5 * np.log(s.V).sum())))
        print(o[-1], flush=True)
    return o


def enum(G, c):
    """sum over integer vectors of exp(-n G n / 2), all terms with n G n / 2 < c (Fincke-Pohst)"""
    R = np.linalg.cholesky(G).T; n = len(G); x = np.zeros(n); cnt = 0
    def rec(i, rest):
        nonlocal cnt
        if i < 0: cnt += 1; return 1.
        o = R[i, i + 1:] @ x[i + 1:] / R[i, i]; h = math.sqrt(max(rest, 0)) / R[i, i]; t = 0.
        for k in range(math.ceil(-o - h), math.floor(-o + h) + 1): x[i] = k; y = (R[i, i] * (k + o)) ** 2; t += math.exp(-y / 2) * rec(i - 1, rest - y)
        x[i] = 0; return t
    return rec(n - 1, 2 * c), cnt


def flux():
    v = range(6); E = list(itertools.combinations(v, 2)); T = list(itertools.combinations(v, 3)); H = [t for t in itertools.combinations(v, 4) if 0 in t]; d1 = np.zeros((20, 15)); d2 = np.zeros((10, 20)); o = []
    for a, t in enumerate(T):
        for i in range(3): d1[a, E.index(t[:i] + t[i + 1:])] = (-1) ** i
    for a, t in enumerate(H):
        for i in range(4): d2[a, T.index(t[:i] + t[i + 1:])] = (-1) ** i
    assert not (d2 @ d1).any(); c = [i for i, e in enumerate(E) if 0 not in e]
    for sd, scale in ((1, .6), (2, .9), (3, 1.2)):
        w = scale * np.exp(np.random.default_rng([204, 50 + sd]).normal(0, .4, 20)); G = d2 @ np.diag(1 / w) @ d2.T; Kc = (d1.T @ np.diag(w) @ d1)[np.ix_(c, c)]; a, na = enum(G, 32.); b, nb = enum(4 * math.pi ** 2 * np.linalg.inv(G), 32.)
        gauss = 5 * math.log(2 * math.pi) + .5 * np.log(w).sum() - .5 * np.linalg.slogdet(Kc)[1]; o.append(dict(scale=scale, ln_flux_sum=math.log(a), flux_states=na, ln_angle_gauss=float(gauss), ln_theta=math.log(b), theta_terms=nb, diff=float(math.log(a) - gauss - math.log(b)))); print(o[-1], flush=True)
    return o


def flip(k=None):
    """move one point along a line until a rebuild adds one link (2 -> 4 simplices); fit the powers of delta"""
    if k is None:
        from multiprocessing import Pool
        with Pool(3) as P: return P.map(flip, range(3))
    L = 3.5; X = points(L, 1); rng = np.random.default_rng([204, 99, k])
    def at(p, u, t): Z = X.copy(); Z[p] = (Z[p] + t * u) % L; return Net(Z, L)
    sig = lambda s: (s.n1, s.n4, hash(s.t.tobytes()) ^ hash(s.link.tobytes()))
    while True:
        p = int(rng.integers(len(X))); u = rng.normal(size=4); u /= np.linalg.norm(u); a, b = 0., .02
        try:
            A, B = at(p, u, a), at(p, u, b)
            if sig(A) == sig(B): continue
            while b - a > 1e-9:
                m = (a + b) / 2; M = at(p, u, m)
                if sig(M) == sig(A): a = m
                else: b, B = m, M
                if b - a < 1e-4 and (abs(B.n1 - A.n1), abs(B.n4 - A.n4)) != (1, 2): break
            if b - a > 1e-9: continue
            t0 = (a + b) / 2; new = 1 if B.n1 > A.n1 else -1; ds = np.array([1e-4, 5e-5, 2e-5, 1e-5]); N_, O_ = [at(p, u, t0 + new * x) for x in ds], [at(p, u, t0 - new * x) for x in ds]
        except AssertionError: continue                                          # qhull cannot order points this close to the switch
        if len({sig(s) for s in N_}) != 1 or len({sig(s) for s in O_}) != 1: continue
        ln, lo = [s.logs() for s in N_], [s.logs() for s in O_]; fit = lambda q, f: float(np.polyfit(np.log(ds), [x[f] for x in q], 1)[0])
        return dict(links=[O_[0].n1, N_[0].n1], simplices=[O_[0].n4, N_[0].n4], power_with_link={f: fit(ln, f) for f in ln[0]}, power_without={f: fit(lo, f) for f in lo[0]}, smallest_w1=[float(s.w1.min()) for s in N_])


def sphere():
    """mean number of Delaunay 4-simplices for n uniform points on the 4-sphere = facets of their hull.  Hyperplane offset density of 5 points ~ (1 - h^2)^7; one-point offset ~ (1 - h^2)."""
    import mpmath as mp
    mp.mp.dps = 30; F = lambda h: (2 + 3 * h - h ** 3) / 4; c = 1 / mp.quad(lambda h: (1 - h * h) ** 7, [-1, 1])
    def mean(n): s = 1 / mp.sqrt(n); P = [mp.mpf(1)] + [1 - x * s for x in (.5, 1, 2, 3, 4, 6, 8, 11) if x * s < 2] + [mp.mpf(-1)]; return 2 * mp.binomial(n, 5) * c * mp.quad(lambda h: (1 - h * h) ** 7 * F(h) ** (n - 5), P[::-1])
    o = dict(check_n6=float(mean(6)), hulls=[], exact=[])
    for n, reps in ((30, 400), (200, 60)):
        r = np.random.default_rng([204, n]); q = []
        for _ in range(reps): Y = r.normal(size=(n, 5)); q.append(len(ConvexHull(Y / np.linalg.norm(Y, axis=1)[:, None]).simplices))
        o['hulls'].append(dict(n=n, reps=reps, mean=float(np.mean(q)), se=float(np.std(q, ddof=1) / math.sqrt(reps)), exact=float(mean(n))))
    ns = [10 ** 6 * 4 ** k for k in range(5)]; y = [mean(n) for n in ns]; o['exact'] = [[n, float(v / n)] for n, v in zip(ns, y)]
    a = mp.lu_solve(mp.matrix([[mp.mpf(n) ** (1 - mp.mpf(j) / 2) for j in range(5)] for n in ns]), mp.matrix(y)); iR = 12 * mp.sqrt(8 * mp.pi ** 2 / 3)
    c4 = a[1] / iR; o.update(lead=float(a[0]), lead_expected=286 / 9, coefficient_sqrt_n=float(a[1]), integral_R_per_sqrt_n=float(iR), c4=float(c4)); e = .303; o['shift_kappa'] = dict(e=e, angle=float(c4 / 2 * mp.log(e / mp.sqrt(2 * mp.pi))), flux=float(1.5 * c4 * mp.log(mp.sqrt(2 * mp.pi) / e))); print(json.dumps(o, indent=1)); return o


if __name__ == '__main__': OUT.mkdir(parents=True, exist_ok=True); r = globals()[sys.argv[1]](); (OUT / f'{sys.argv[1]}.json').write_text(json.dumps(r, indent=1) + '\n')

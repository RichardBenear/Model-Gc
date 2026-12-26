"""EX-GC207: ONE photon-type field on n random points of a 4-sphere of volume n, exact curved cells (EX-GC206 amendment 1), no ripple.  Two forms on the same kind of network.
site   a tangent vector at every point (4 numbers, like the 4 of the fermion) with parallel transport and the Ricci term, minus two ghost scalars:
       ln Z = -(1/2) ln det(D1 + m^2) + ln det(D0 + m^2), D1 = -(covariant Laplacian) + 3/R^2; every determinant relative to the cell volumes
link   the exactly gauge-invariant form: one angle per link, energy w2 (flux)^2 / (2 e^2) per triangle, w2 = dual area / area; gauge group sum normalised to 1
       angle law  weight exp(-energy)                        -> (e/sqrt(2 pi))^(N1-N0+1) det(K_red)^(-1/2) for small e
       flux law   whole-number fluxes, sum over m of exp(-e^2 m^2/(2 w2) + i m flux)   -> the same times prod sqrt(2 pi w2)/e
       at finite e: det(1 + 2 pi K_red)^(-1/2) with each triangle's exact value and exact curvature at zero flux; a link that costs nothing then counts exactly 1
python src/exgc207.py test | site <stop core-h> | link <stop core-h> | fix | big <stop> | geo <stop>"""
import os; os.environ['OPENBLAS_NUM_THREADS'] = os.environ['OMP_NUM_THREADS'] = '1'
import itertools, json, math, platform, sys, time
from multiprocessing import Pool
import numpy as np
from scipy.spatial import ConvexHull
import exgc206 as F, exgc206_exact as E
OUT = F.OUT.parent / 'EX-GC207'; MASS = (.6, .2); ES = (.303, 1.); SITE = {96: 537, 192: 268, 384: 152, 768: 81, 1536: 29}; LINK = {96: 400, 192: 200, 384: 70, 768: 12}
radius = lambda n: (3 * n / (8 * math.pi ** 2)) ** .25; half = lambda A: -float(np.log(np.diag(np.linalg.cholesky(A))).sum())


def frames(X): return np.linalg.svd(X[:, None, :])[2][:, 1:]                       # four tangent vectors (rows) per point


def carry(X, T, i, j): c = (X[i] * X[j]).sum(1); a = np.einsum('nab,nb->na', T[i], X[j]); b = np.einsum('nab,nb->na', T[j], X[i]); return np.einsum('nac,nbc->nab', T[i], T[j]) - a[:, :, None] * b[:, None] / (1 + c)[:, None, None]


def site(a):
    """per mass: rough vector, vector with Ricci term, scalar (all -(1/2) ln det relative to volumes); then sum ln V, tr G of the vector per point"""
    n, seed = a; t = time.process_time(); X = F.points(n, seed); R = radius(n); L, s, V = E.cells(X, R); s = (s + s.T) / 2; w = s / L; i, j = np.nonzero(s > 0); S = float(np.log(V).sum()); T = frames(X); K = np.zeros((n, 4, n, 4)); K[i, :, j, :] = -w[i, j][:, None, None] * carry(X, T, i, j); K = K.reshape(4 * n, 4 * n); dg = np.diag_indices(4 * n); d = np.repeat(w.sum(1), 4); v = np.repeat(V, 4); o = []
    for m in MASS: Q = [m * m, m * m + 3 / R ** 2]; f = []; [(K.__setitem__(dg, d + q * v), f.append(half(K) + 2 * S)) for q in Q]; o += [*f, half(np.diag(w.sum(1) + m * m * V) - w) + .5 * S]
    return n, seed, [*o, S], time.process_time() - t


def solid(a, b, c):
    """area of the unit-sphere triangle a b c (rows of vectors); differences are taken from b, so thin triangles with a right angle at b keep full precision"""
    e, f = a - b, c - b; e, f = e - (e * b).sum(1)[:, None] * b, f - (f * b).sum(1)[:, None] * b; g = (e * e).sum(1) * (f * f).sum(1) - (e * f).sum(1) ** 2; return 2 * np.arctan2(np.sqrt(np.maximum(g, 0)), 1 + (a * b).sum(1) + (b * c).sum(1) + (a * c).sum(1))


def network(X, R, cells=True):
    """links, triangles (three links each, signs + + -), w1 = dual volume / length, w2 = dual area / area, V"""
    n = len(X); H = ConvexHull(X); I = np.sort(H.simplices, 1); Y = X[I]; cen = {}
    for k in (3, 4, 5):
        for f in itertools.combinations(range(5), k): A = Y[:, list(f)]; y = np.linalg.solve(A @ np.swapaxes(A, 1, 2), np.ones((len(I), k, 1)))[..., 0]; c = np.einsum('tk,tkx->tx', y, A); cen[f] = c / np.linalg.norm(c, axis=1)[:, None]
    def side(f, g): v = next(iter(set(g) - set(f))); A = Y[:, list(f)]; q = Y[:, v]; e = q - np.einsum('tk,tkx->tx', np.linalg.solve(A @ np.swapaxes(A, 1, 2), (A @ q[..., None]))[..., 0], A); return np.sign((cen[g] * e).sum(1))
    full = tuple(range(5)); key, w = [], []
    for f in itertools.combinations(range(5), 3): key.append(I[:, list(f)]); w.append(sum(side(f, g) * side(g, full) * solid(cen[f], cen[g], cen[full]) for g in (tuple(sorted(f + (v,))) for v in full if v not in f)))
    U, inv = np.unique(np.concatenate(key), axis=0, return_inverse=True); D2 = np.bincount(inv.ravel(), np.concatenate(w)); w2 = D2 / solid(X[U[:, 0]], X[U[:, 1]], X[U[:, 2]])
    if not cells: return dict(U=U, w2=w2, n4=len(I))
    L, s, V = E.cells(X, R); s = (s + s.T) / 2
    lk = np.unique(np.concatenate([U[:, [0, 1]], U[:, [1, 2]], U[:, [0, 2]]]), axis=0); ix = np.zeros((n, n), int); ix[lk[:, 0], lk[:, 1]] = np.arange(len(lk)); t = np.stack([ix[U[:, 0], U[:, 1]], ix[U[:, 1], U[:, 2]], ix[U[:, 0], U[:, 2]]], 1); a, b = lk.T
    return dict(lk=lk, U=U, t=t, w1=s[a, b] / L[a, b], w2=w2, V=V, n4=len(I), missing=int((s > 0).sum() // 2 - len(lk)), hull=H)


def tree(lk, n, root=0):
    nb = [[] for _ in range(n)]; [(nb[a].append((b, e)), nb[b].append((a, e))) for e, (a, b) in enumerate(lk.tolist())]; seen = {root}; st = [root]; T = []
    for v in st: [(seen.add(u), st.append(u), T.append(e)) for u, e in nb[v] if u not in seen]
    return np.array(T)


def Kmat(N, w, root=0):
    m = len(N['lk']); K = np.zeros((m, m)); sg = (1., 1., -1.); [np.add.at(K, (N['t'][:, p], N['t'][:, q]), w * sg[p] * sg[q]) for p in range(3) for q in range(3)]; c = np.setdiff1d(np.arange(m), tree(N['lk'], len(N['V']), root)); return K[np.ix_(c, c)]


def flux_law(x):
    """x = w2 / e^2: ln of sum_m exp(-m^2/(2x)) and the mean of m^2 (the curvature at zero flux)"""
    x = np.maximum(x, 1e-12); m = np.arange(1, 9)[:, None]; o = np.empty((2, len(x))); k = x < 1; q = 2 * np.exp(-m * m / (2 * x[k])); z = 1 + q.sum(0); o[0, k] = np.log(z); o[1, k] = (m * m * q).sum(0) / z
    y = x[~k]; q = 2 * np.exp(-2 * np.pi ** 2 * m * m * y); z = 1 + q.sum(0); o[0, ~k] = .5 * np.log(2 * np.pi * y) + np.log(z); o[1, ~k] = y - 4 * np.pi ** 2 * y * y * (m * m * q).sum(0) / z; return o


def link(a, root=0):
    """[N1, N2, N4, half sum ln w1, half sum ln w2, half sum ln V, -(1/2) ln det K_red, then for each e: angle law, flux law]"""
    n, seed = a; t = time.process_time(); N = network(F.points(n, seed), radius(n)); K = Kmat(N, N['w2'], root); o = [len(N['lk']), len(N['U']), N['n4'], *(.5 * float(np.log(N[k]).sum()) for k in ('w1', 'w2', 'V')), half(K)]; dg = np.diag_indices(len(K))
    for e in ES if n <= 384 else (): A = K * (2 * np.pi / e ** 2); A[dg] += 1; o.append(half(A)); z, c = flux_law(N['w2'] / e ** 2); A = Kmat(N, 2 * np.pi * c, root); A[dg] += 1; o.append(float(z.sum()) + half(A))
    return n, seed, o + [0.] * (7 + 2 * len(ES) - len(o)), time.process_time() - t


def repair(a):
    """amendment: half sum ln w2 and smallest w2 with the precise triangle areas; networks whose first run failed are redone in full"""
    n, seed, bad = a; t = time.process_time(); w = network(F.points(n, seed), radius(n))['w2']; return n, seed, .5 * float(np.log(w).sum()), float(w.min()), link((n, seed))[2] if bad else None, time.process_time() - t


def fix():
    Z = {k: v.copy() for k, v in np.load(OUT / 'link.npz').items()}
    with Pool(4) as P: Rr = P.map(repair, [(int(k[1:]), int(r[0]), bool(np.isnan(r).any())) for k in Z for r in Z[k]], chunksize=1)
    ch = []; bad = 0
    for n, seed, h, lo, full, _ in Rr:
        i = np.flatnonzero(Z[f'n{n}'][:, 0] == seed)[0]; r = Z[f'n{n}'][i]
        if full: bad += 1; r[1:] = full
        else: ch.append(abs(r[5] - h))
        r[5] = h
    np.savez_compressed(OUT / 'link.npz', **Z); m = dict(redone=bad, smallest_w2=min(r[3] for r in Rr), largest_change=max(ch), changed_over_1e_3=int((np.array(ch) > 1e-3).sum()), nan_left=int(sum(np.isnan(z).sum() for z in Z.values())), core_h=sum(r[5] for r in Rr) / 3600); (OUT / 'fix.json').write_text(json.dumps(m, indent=1) + '\n'); print(m)


CH = (.1, .303, .6, 1., 2., 4.); BIG = {192: 600, 384: 350, 768: 200, 1536: 110, 3072: 56, 6144: 24}


def big(a):
    """amendment 1: geometry part of the flux law only; [N1, N2, half sum ln w2, then sum ln (sum over m) for each charge in CH]"""
    n, seed = a; t = time.process_time(); N = network(F.points(n, seed), radius(n), False); return n, seed, [3 * n - 6 + N['n4'] / 2, len(N['U']), .5 * float(np.log(np.abs(N['w2'])).sum()), *(float(flux_law(N['w2'] / e ** 2)[0].sum()) for e in CH)], time.process_time() - t


def fixbig():
    for f in ('big', 'geo'):
        Z = {k: v.copy() for k, v in np.load(OUT / f'{f}.npz').items()}; q = [(k, i) for k in Z for i in np.flatnonzero(np.isnan(Z[k]).any(1))]
        for k, i in q: Z[k][i, 1:] = big((int(k[1:]), int(Z[k][i, 0])))[2]
        np.savez_compressed(OUT / f'{f}.npz', **Z); print(f, 'networks redone', len(q))


def run(kind, stop):
    f, C = dict(site=(site, SITE), link=(link, LINK), big=(big, BIG), geo=(big, LINK))[kind]; todo = sorted(((k + .5) / c, n, k) for n, c in C.items() for k in range(c)); used = 0.; Rr = []; t0 = time.time()
    with Pool(4) as P:
        for r in P.imap(f, [(n, k) for _, n, k in todo], chunksize=1):
            Rr.append(r); used += r[3] / 3600
            if used > stop: P.terminate(); break
    np.savez_compressed(OUT / f'{kind}.npz', **{f'n{n}': np.array([[r[1], *r[2]] for r in Rr if r[0] == n]) for n in C}); m = dict(tasks=len(Rr), planned=len(todo), core_h=used, wall_s=time.time() - t0, platform=platform.platform(), python=platform.python_version(), numpy=np.__version__); (OUT / f'{kind}_run.json').write_text(json.dumps(m, indent=1) + '\n'); print(m)


def test():
    n = 384; X = F.points(n, 10 ** 6); R = radius(n); L, s, V = E.cells(X, R); s = (s + s.T) / 2; w = s / L; i, j = np.nonzero(s > 0); T = frames(X); U = carry(X, T, i, j); print('transport is a rotation', abs(U @ np.swapaxes(U, 1, 2) - np.eye(4)).max())
    K = np.zeros((n, 4, n, 4)); K[i, :, j, :] = -w[i, j][:, None, None] * U; K = K.reshape(4 * n, 4 * n); K[np.diag_indices(4 * n)] += np.repeat(w.sum(1), 4) + 3 / R ** 2 * np.repeat(V, 4); v = np.repeat(V ** -.5, 4); q = np.linalg.eigvalsh(K * v * v[:, None]) * R ** 2; print('vector levels x R^2 (exact 4 x5, 6 x10, 10 x14, 12 x35):', [round(float(q[a:b].mean()), 2) for a, b in ((0, 5), (5, 15), (15, 29), (29, 64))])
    for n in (96, 384, 1536): N = network(F.points(n, 10 ** 6), radius(n)); R = radius(n); A = solid(*(F.points(n, 10 ** 6)[N['U'][:, k]] for k in range(3))) * R * R; print(n, 'missing links', N['missing'], 'Euler', n - len(N['lk']) + len(N['U']) - 1.5 * N['n4'], 'min w2 %.1e' % N['w2'].min(), 'sum area x dual area / (6 n)', (N['w2'] * A * A).sum() / 6 / n)
    N = network(F.points(96, 5), radius(96)); print('gauge invariance: the tree root does not matter', half(Kmat(N, N['w2'], 0)) - half(Kmat(N, N['w2'], 50)))
    r1 = N['w1'] ** -.5; m = len(r1); K = np.zeros((m, m)); sg = (1, 1, -1); [np.add.at(K, (N['t'][:, p], N['t'][:, q]), N['w2'] * sg[p] * sg[q]) for p in range(3) for q in range(3)]; ev = np.linalg.eigvalsh(K * r1 * r1[:, None]); print('zero modes', int((ev < 1e-9).sum()), 'expected', 95, '| photon levels x R^2 (exact 6 x10, 12 x35)', (ev[95:105] * radius(96) ** 2).round(2))
    x = np.array([.01, .3, .999, 1., 3.]); print('flux law, both series agree at 1:', flux_law(x)[:, 2:4]); [print(k, n, 'time %.2f' % r[3]) for k, n in (('site', 384), ('site', 1536), ('link', 96), ('link', 192), ('link', 384)) for r in [(site if k == 'site' else link)((n, 10 ** 6))]]; print('root 0 / 50 at finite e:', np.subtract(link((96, 3), 0)[2], link((96, 3), 50)[2]).round(3))


if __name__ == '__main__': OUT.mkdir(parents=True, exist_ok=True); globals()[sys.argv[1]]() if sys.argv[1] in ('test', 'fix', 'fixbig') else run(sys.argv[1], float(sys.argv[2]))

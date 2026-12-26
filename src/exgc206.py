"""EX-GC206: ONE Wilson-Dirac field (mass .6, Wilson r = 1 and .5) on n random points of a 4-sphere of volume n; no ripple.  ln weight = + ln det(D + m) = ln det K - 4 sum ln V.
Two cell constructions on the same points: 'built' = flat cells in each point's normal coordinates (EX-GC202, 203), 'true' = geodesic Voronoi cells, proper volumes and areas (EX-GC205 post hoc).
Spinors live in the constant frame of R^5 (four components): Clifford action gamma(v), transport from j to i = (1 + gamma(xi) gamma(xj)) / norm, chirality gamma(x).
K_ii = m V + (r/2) sum s, K_ij = (s/2)(gamma(n_ij) - r) U_ij.  In the basis of chirality: det K = det(P) det(Q + B^+ P^-1 B), all Hermitian positive.
python src/exgc206.py run <stop core-h> | controls <stop core-h> | test"""
import os; os.environ['OPENBLAS_NUM_THREADS'] = os.environ['OMP_NUM_THREADS'] = '1'
import json, math, platform, sys, time
from multiprocessing import Pool
import numpy as np, scipy.linalg as sl
import exgc205 as G, exgc205_cells as C
OUT = G.SRC.parent / 'results/EX-GC206'; MF = .6; RS = (1., .5)
_p = [np.array(a, complex) for a in ([[0, 1], [1, 0]], [[0, -1j], [1j, 0]], [[1, 0], [0, -1]])]; _1 = np.eye(2)
GAM = np.array([np.kron(_p[0], s) for s in _p] + [np.kron(_p[1], _1), np.kron(_p[2], _1)])


def points(n, seed): x = np.random.default_rng([206, n, seed]).normal(size=(n, 5)); return x / np.linalg.norm(x, axis=1)[:, None]


def cells(X, R):
    """link areas s, lengths l and volumes V of both constructions"""
    n = len(X); s1, q1, s2 = (np.zeros((n, n)) for _ in range(3)); V2 = np.zeros(n); L = np.ones((n, n))
    for i in range(n):
        J, D, r, _ = G.near(X, i, -R); L[i, J] = r; J1, s, l, _ = G.cell(X, i, -R); s1[i, J1] = s; g = 2 * R * np.tan(np.minimum(r / (2 * R), 1.5)); Y = D * (g / np.maximum(r, 1e-300))[:, None]; rc = 2.6
        while True:
            k = np.flatnonzero((r > 1e-9) & (g < rc)); q, f, need, m = C.star(Y[k]) if len(k) > 5 else (0, 0, np.inf, 0)
            if need <= rc: break
            rc = min(need + 1e-9, 1.4 * rc)
        h2 = (g[k] / 2) ** 2 / R ** 2; s2[i, k] = np.where(q > 0, q * (1 + h2) ** -1.5 * np.exp(-2 * f / np.where(q > 0, q, 1) / R ** 2), 0.); v = q @ g[k] / 8; V2[i] = v * math.exp(-2.5 * m / v / R ** 2)
    np.fill_diagonal(L, 1.); s1 = (s1 + s1.T) / 2; return L, dict(built=(s1, (s1 * L).sum(1) / 8), true=((s2 + s2.T) / 2, V2))


def spin(X, i, j):
    """chirality blocks for the pairs i, j: hop++ , hop--, and gamma(n) hop +-"""
    g = np.einsum('na,abc->nbc', X, GAM); w, E = np.linalg.eigh(g); Em, Ep = E[:, :, :2], E[:, :, 2:]; c = (X[i] * X[j]).sum(1); U = (np.eye(4) + g[i] @ g[j]) / np.sqrt(2 * (1 + c))[:, None, None]
    t = X[j] - c[:, None] * X[i]; t /= np.linalg.norm(t, axis=1)[:, None]; T = np.einsum('na,abc->nbc', t, GAM); H = lambda a: np.conj(np.swapaxes(a, 1, 2)); return H(Ep[i]) @ U @ Ep[j], H(Em[i]) @ U @ Em[j], H(Ep[i]) @ T @ U @ Em[j]


def lndet(s, V, i, j, S, r, m=MF):
    n = len(V); h = s[i, j][:, None, None] / 2; d = np.repeat(m * V + r / 2 * s.sum(1), 2)
    def full(b): A = np.zeros((n, 2, n, 2), complex); A[i, :, j, :] = b; return A.reshape(2 * n, 2 * n)
    P, Q, B = full(-r * h * S[0]), full(-r * h * S[1]), full(h * S[2]); P[np.diag_indices(2 * n)] += d; Q[np.diag_indices(2 * n)] += d
    c = np.linalg.cholesky(P); Y = sl.solve_triangular(c, B, lower=True, check_finite=False); Q += np.conj(Y.T) @ Y; return 2 * float(np.log(np.diag(c).real).sum() + np.log(np.diag(np.linalg.cholesky(Q)).real).sum())


def one(a):
    """per construction: [ln det K at r = 1, at r = .5, scalar -(1/2) ln det K_s at masses .2, .6, 1.2 (the EX-GC205 quantities), sum ln V]"""
    n, seed = a; t = time.process_time(); X = points(n, seed); R = (3 * n / (8 * math.pi ** 2)) ** .25; L, c = cells(X, R); i, j = np.nonzero((c['built'][0] + c['true'][0]) > 0); S = spin(X, i, j); o = {}
    for k, (s, V) in c.items(): w = s / L; K = np.diag(w.sum(1)) - w; o[k] = [*(lndet(s, V, i, j, S, r) for r in RS), *(-float(np.log(np.diag(np.linalg.cholesky(K + np.diag(m * m * V)))).sum()) for m in G.MASS), float(np.log(V).sum())]
    return dict(n=n, seed=seed, **o, cpu=time.process_time() - t)


def test():
    n = 96; X = points(n, 0); R = (3 * n / (8 * math.pi ** 2)) ** .25; L, c = cells(X, R); s, V = c['true']; i, j = np.nonzero(s > 0); K = np.zeros((n, 4, n, 4), complex); gx = np.einsum('na,abc->nbc', X, GAM); r = 1.
    for a, b in zip(i, j): cc = X[a] @ X[b]; U = (np.eye(4) + gx[a] @ gx[b]) / math.sqrt(2 * (1 + cc)); t = X[b] - cc * X[a]; t /= np.linalg.norm(t); K[a, :, b] = s[a, b] / 2 * (np.einsum('a,abc->bc', t, GAM) - r * np.eye(4)) @ U
    for a in range(n): K[a, :, a] += (MF * V[a] + r / 2 * s[a].sum()) * np.eye(4)
    print('chirality route - full determinant', lndet(s, V, i, j, spin(X, i, j), 1.) - np.linalg.slogdet(K.reshape(4 * n, 4 * n))[1])
    a, b, e = 3, int(np.argmax(s[3])), np.random.default_rng(1).normal(size=5); U = (np.eye(4) + gx[a] @ gx[b]) / math.sqrt(2 * (1 + X[a] @ X[b])); W = np.eye(5) + 2 * np.outer(X[a], X[b]) - np.outer(X[a] + X[b], X[a] + X[b]) / (1 + X[a] @ X[b]); g = lambda v: np.einsum('a,abc->bc', v, GAM); print('transport turns vectors as it should', abs(U @ g(e) @ U.conj().T - g(W @ e)).max(), abs(W @ X[b] - X[a]).max())
    n = 384; X = points(n, 0); R = (3 * n / (8 * math.pi ** 2)) ** .25; L, c = cells(X, R); s, V = c['true']; i, j = np.nonzero(s > 0); S = spin(X, i, j); B = np.zeros((n, 2, n, 2), complex); B[i, :, j, :] = s[i, j][:, None, None] / 2 * S[2]; v = np.repeat(V ** -.5, 2); q = np.linalg.svd(B.reshape(2 * n, 2 * n) * v[:, None] * v, compute_uv=False)
    print('naive Dirac levels x R (exact sphere: 2, four times, among doublers):', np.round(np.sort(q)[:12] * R, 3)); A = np.zeros((n, 2, n, 2), complex); A[i, :, j, :] = -s[i, j][:, None, None] / 2 * S[0]; A = A.reshape(2 * n, 2 * n); A[np.diag_indices(2 * n)] += np.repeat(s.sum(1) / 2, 2); Am = np.zeros((n, 2, n, 2), complex); Am[i, :, j, :] = -s[i, j][:, None, None] / 2 * S[1]; Am = Am.reshape(2 * n, 2 * n); Am[np.diag_indices(2 * n)] += np.repeat(s.sum(1) / 2, 2); Bq = B.reshape(2 * n, 2 * n); D = np.block([[A, Bq], [-Bq.conj().T, Am]]); u = np.repeat(1 / np.sqrt(V), 2); u = np.concatenate([u, u]); ev = np.linalg.eigvals(D * u[:, None] * u); k = np.argsort(abs(ev.real + 1j * ev.imag))[:12]; print('Wilson levels x R:', np.round(ev[k] * R, 2))
    for n in (96, 384, 768): r_ = one((n, 0)); print(n, 'time %.2f' % r_['cpu'], 'ln det K / n', [round(x / n, 4) for x in r_['true']])


def control(a):
    n, seed = a; r = G.sphere(50000 + seed, n); return n, 50000 + seed, r['W']


def controls(stop):
    """more spheres with the scalar and the cell volumes only (EX-GC205 construction, new seeds); they fix the means of the control quantities"""
    NS = (96, 192, 384, 768, 1536); todo = sorted(((k + .5) * n / 460000, n, k) for n in NS for k in range(460000 // n)); t0 = time.time(); Rr = []
    with Pool(4) as P:
        for r in P.imap(control, [(n, k) for _, n, k in todo], chunksize=4):
            Rr.append(r)
            if (time.time() - t0) * 4 / 3600 > stop: P.terminate(); break
    np.savez_compressed(OUT / 'controls.npz', **{f'n{n}': np.array([[r[1], *r[2]] for r in Rr if r[0] == n]) for n in NS}); print('controls', len(Rr), 'of', len(todo), 'core-h', (time.time() - t0) * 4 / 3600)


def run(stop):
    sizes = json.loads((OUT / 'design.json').read_text()); todo = sorted(((k + .5) / c, n, k) for n, c in ((int(a), b) for a, b in sizes.items()) for k in range(c)); used = 0.; Rr = []; t0 = time.time()
    with Pool(4) as P:
        for r in P.imap(one, [(n, k) for _, n, k in todo], chunksize=1):
            Rr.append(r); used += r['cpu'] / 3600
            if used > stop: P.terminate(); break
    np.savez_compressed(OUT / 'sphere.npz', **{f'n{n}': np.array([[r['seed'], *r['built'], *r['true']] for r in Rr if r['n'] == n]) for n in map(int, sizes)}); m = dict(tasks=len(Rr), planned=len(todo), core_h=used, wall_s=time.time() - t0, platform=platform.platform(), python=platform.python_version(), numpy=np.__version__); (OUT / 'run.json').write_text(json.dumps(m, indent=1) + '\n'); print(m)


if __name__ == '__main__': OUT.mkdir(parents=True, exist_ok=True); test() if sys.argv[1] == 'test' else globals()[sys.argv[1]](float(sys.argv[2]))

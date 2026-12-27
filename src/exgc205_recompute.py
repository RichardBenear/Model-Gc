"""EX-GC205, separate path (imports nothing from exgc205*.py; shares the seeds and the point recipes).  Cells from scipy's Delaunay and hull volumes, normal coordinates from a different frame,
eigenvalues instead of Cholesky; long-wave sum through its third derivative; kappa from exact elimination on size quadruples; alpha from ordinary least squares."""
import os; os.environ["OPENBLAS_NUM_THREADS"] = "1"
import itertools, json, math
from pathlib import Path
import numpy as np
from scipy.spatial import ConvexHull, Delaunay
OUT = Path(__file__).resolve().parents[1] / 'results/EX-GC205'


def ln_weights(n, nb):
    w = np.zeros((n, n)); V = np.zeros(n)
    for i in range(n):
        J, Y = nb(i); P = np.vstack([np.zeros(4), Y]); T = Delaunay(P).simplices; T = T[(T == 0).any(1)]; C = np.array([np.linalg.solve(2 * (P[t[t != 0]]), (P[t[t != 0]] ** 2).sum(1)) for t in T])
        for a in np.unique(T[T != 0]):
            l = np.linalg.norm(P[a]); c = C[(T == a).any(1)]; U = np.linalg.svd(P[a][None] / l)[2][1:]; s = ConvexHull(c @ U.T, qhull_options='QJ Pp').volume; j = J[a - 1]; w[i, j] += s / l / 2; w[j, i] += s / l / 2; V[i] += s * l / 16; V[j] += s * l / 16
    K = np.diag(w.sum(1)) - w; return [*(-.5 * np.log(np.linalg.eigvalsh(K + np.diag(m * m * V))).sum() for m in (.2, .6, 1.2)), np.log(V).sum()]


def cells():
    Z = np.load(OUT / 'sphere.npz'); F = {r['seed']: r for r in json.loads((OUT / 'flat.json').read_text())['runs']}; o = {}
    for n, s in ((96, 0), (192, 3), (384, 1)):
        x = np.random.default_rng([205, 2, n, s]).normal(size=(n, 5)); x /= np.linalg.norm(x, axis=1)[:, None]; R = (3 * n / (8 * math.pi ** 2)) ** .25
        def nb(i): k = np.array([j for j in range(n) if j != i]); c = x[k] @ x[i]; B = np.linalg.svd(x[i][None])[2][1:]; t = x[k] @ B.T; t /= np.linalg.norm(t, axis=1)[:, None]; r = R * np.arccos(c); q = r < 4.6; return k[q], (t * r[:, None])[q]
        rec = Z[f'n{n}']; rec = rec[rec[:, 0] == s][0, 1:5]; o[f'sphere {n}'] = float(np.abs(np.array(ln_weights(n, nb)) - rec).max())
    X = np.random.default_rng([205, 1, 5]).random((256, 4)) * 4; sh = np.array(list(itertools.product((-4, 0, 4), repeat=4)))
    def nf(i): Y = (X[None] - X[i] + sh[:, None]).reshape(-1, 4); r = np.linalg.norm(Y, axis=1); q = (r > 0) & (r < 3.6); return np.tile(np.arange(256), 81)[q], Y[q]
    o['flat'] = float(np.abs(np.array(ln_weights(256, nf)) - F[5]['W']).max()); return o


def third(u, h):
    """third difference of -(1/2) sum g ln(l(l+3) + u): convergent, no subtraction needed"""
    l = np.arange(0, 100000.); g = (l + 1) * (l + 2) * (2 * l + 3) / 6; x = l * (l + 3) + u; big = x > 1e4; t = np.where(big, 2 * h ** 3 * 2 / x ** 3, np.log(x + 2 * h) - 2 * np.log(x + h) + 2 * np.log(x - h) - np.log(x - 2 * h)); return -.5 * (g * t).sum()


def geodesic_cells(n=768, seed=2, M=6_000_000):
    """post hoc cells: proper volumes by throwing points on the sphere, proper link areas by sampling the facet between its corner points; against the first-order formulas of exgc205_cells.py"""
    import exgc205_cells as C, exgc205 as G
    from scipy.spatial import cKDTree
    x = np.random.default_rng([205, 2, n, seed]).normal(size=(n, 5)); x /= np.linalg.norm(x, axis=1)[:, None]; r = np.random.default_rng(1); cnt = np.zeros(n); T = cKDTree(x)
    for _ in range(12): y = r.normal(size=(M // 12, 5)); y /= np.linalg.norm(y, axis=1)[:, None]; cnt += np.bincount(T.query(y)[1], minlength=n)
    Vmc = cnt / M * n; R = (3 * n / (8 * math.pi ** 2)) ** .25; V, dev = [], []; H = ConvexHull(x); cc = H.equations[:, :5]                          # unit normals = circumcentres on the sphere
    for i in range(0, 60):
        _, D, rr, _ = G.near(x, i, -R); g = 2 * R * np.tan(np.minimum(rr / (2 * R), 1.5)); Y = D * (g / np.maximum(rr, 1e-300))[:, None]; k = np.flatnonzero((rr > 1e-9) & (g < 6)); q, f, need, m = C.star(Y[k]); v = q @ g[k] / 8; V.append(v * math.exp(-2.5 * m / v / R ** 2))
        if i < 12:
            for a in np.argsort(-q)[:3]:
                j = k[a]; h2 = (g[j] / 2) ** 2 / R ** 2; form = q[a] * (1 + h2) ** -1.5 * math.exp(-2 * f[a] / q[a] / R ** 2); mid = x[i] + x[j]; mid /= np.linalg.norm(mid); c = cc[(H.simplices == i).any(1) & (H.simplices == j).any(1)]; e = (x[i] - x[j]) / np.linalg.norm(x[i] - x[j]); B = np.linalg.svd(np.stack([mid, e]))[2][2:]; t = (c @ B.T) / (c @ mid)[:, None]; h = ConvexHull(t); lo, hi = t.min(0), t.max(0); z = lo + r.random((200000, 3)) * (hi - lo); ins = (z @ h.equations[:, :3].T + h.equations[:, 3] <= 0).all(1); dev.append(form / (R ** 3 * np.prod(hi - lo) * np.mean(ins / (1 + (z * z).sum(1)) ** 2)) - 1)
    u = np.array(V) / Vmc[:60] - 1; return dict(n=n, volume_ratio_minus_1=[float(u.mean()), float(u.std())], sampling_noise=float(np.mean(1 / np.sqrt(cnt[:60]))), area_ratio_minus_1=[float(np.mean(dev)), float(np.std(dev))], second_order_scale=float((12 / R ** 2) ** 2 / 1000))


def main():
    from exgc205_score import longwave, smooth                                     # only to test the long-wave function against its third derivative, then to use it
    S = json.loads((OUT / 'score.json').read_text()); o = dict(cells=cells(), geodesic_cells=geodesic_cells(), third_difference=[])
    for u, h in ((1.5, .7), (4., 1.9), (12., 5.)): o['third_difference'].append([u, h, float(third(u, h)), longwave(u + 2 * h) - 2 * longwave(u + h) + 2 * longwave(u - h) - longwave(u - 2 * h)])
    Z = np.load(OUT / 'sphere.npz'); ns = sorted(int(k[1:]) for k in Z.files); m = .6; y = {n: (Z[f'n{n}'][:, 2] + .5 * Z[f'n{n}'][:, 4]).mean() - smooth(n, m) for n in ns}; v = {n: Z[f'n{n}'][:, 4].mean() for n in ns}; I = 12 * math.sqrt(8 * math.pi ** 2 / 3); add = m * m * (math.log(m * m) - 1) / (192 * math.pi ** 2); q = [(96, 384, 1536, 3072), (96, 192, 768, 3072), (192, 384, 1536, 3072)]
    el = lambda t, z: float(np.linalg.solve([[n, n ** .5, 1, n ** -.5] for n in t], [z[n] for n in t])[1] / I); o['kappa_half'] = [el(t, y) + add for t in q]; o['kappa_ln_V'] = [el(t, v) for t in q]
    a = np.array([r['drops'] for r in json.loads((OUT / 'flat.json').read_text())['runs']]).reshape(-1, 5); o['alpha_idle'] = [float(-np.linalg.lstsq(np.stack([a[:, 4], np.ones(len(a))], 1), a[:, k], rcond=None)[0][0]) for k in (1, 2, 3)]
    print(json.dumps(o, indent=1)); print({k: S['mass'][k]['alpha_idle'] for k in S['mass']}); (OUT / 'recompute.json').write_text(json.dumps(o, indent=1) + '\n')


if __name__ == '__main__': main()

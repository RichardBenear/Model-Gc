"""EX-GC207, separate path.  Shares with the main run only the points and the exact cell areas and volumes (checked in EX-GC206).
(1) site photon with vectors kept in R^5 (transport as a 5 x 5 rotation, the normal direction filled in), slogdet; (2) triangle weights from Voronoi polygons (corners sorted by angle, polygon area by angle sums) and the link
determinant without a tree; (3) kappa from other combinations of sizes, no controls, plain linear solve; (4) the stand-in for the flux law against the exact sum over whole-number fluxes on the smallest closed network."""
import os; os.environ['OPENBLAS_NUM_THREADS'] = os.environ['OMP_NUM_THREADS'] = '1'
import itertools, json, math
import numpy as np
from scipy.spatial import ConvexHull
import exgc206 as F, exgc206_exact as E, exgc207 as G, exgc207_score as S, exgc204 as D


def site(n, seed, m=.6):
    X = F.points(n, seed); R = G.radius(n); L, s, V = E.cells(X, R); w = (s + s.T) / 2 / L; A = np.zeros((n, 5, n, 5)); q = m * m + 3 / R ** 2
    for i in range(n):
        A[i, :, i, :] = (w[i].sum() + q * V[i]) * (np.eye(5) - np.outer(X[i], X[i])) + np.outer(X[i], X[i])
        for j in np.flatnonzero(w[i]): u = X[i] + X[j]; W = np.eye(5) + 2 * np.outer(X[i], X[j]) - np.outer(u, u) / (1 + X[i] @ X[j]); A[i, :, j, :] = -w[i, j] * W @ (np.eye(5) - np.outer(X[j], X[j]))
    K0 = np.diag(w.sum(1) + m * m * V) - w; S_ = np.log(V).sum(); return -.5 * np.linalg.slogdet(A.reshape(5 * n, 5 * n))[1] + 2 * S_ + np.linalg.slogdet(K0)[1] - S_


def link(n, seed):
    X = F.points(n, seed); H = ConvexHull(X); C = H.equations[:, :5]; own = {}
    for k, f in enumerate(H.simplices.tolist()): [own.setdefault(t, []).append(k) for t in itertools.combinations(sorted(f), 3)]
    def angle(a, b, c): p, q = a - (a @ b) * b, c - (c @ b) * b; return math.atan2(math.sqrt(max(p @ p * (q @ q) - (p @ q) ** 2, 0)), p @ q)
    tri = sorted(own); lk = sorted({e for t in tri for e in itertools.combinations(t, 2)}); ix = {e: i for i, e in enumerate(lk)}; d1 = np.zeros((len(tri), len(lk))); w2 = np.zeros(len(tri))
    for r, t in enumerate(tri):
        c = C[own[t]]; m = c.mean(0); m /= np.linalg.norm(m); T = c - (c @ m)[:, None] * m; u = T[0] / np.linalg.norm(T[0]); z = np.linalg.svd(X[list(t)])[2][3:]; o = np.linalg.svd(np.vstack([X[list(t)], m, u]))[2]; P = T - (T @ u)[:, None] * u; v = P[np.argmax((P * P).sum(1))]; v = v / np.linalg.norm(v); c = c[np.argsort(np.arctan2(T @ v, T @ u))]; k = len(c)
        area = sum(angle(c[a - 1], c[a], c[(a + 1) % k]) for a in range(k)) - (k - 2) * math.pi; a, b, d = X[list(t)]; w2[r] = area / (angle(a, b, d) + angle(b, d, a) + angle(d, a, b) - math.pi); i, j, l = t; d1[r, [ix[i, j], ix[j, l], ix[i, l]]] = 1, 1, -1
    B = np.zeros((len(lk), n)); B[np.arange(len(lk)), [e[0] for e in lk]] = -1; B[np.arange(len(lk)), [e[1] for e in lk]] = 1; assert not (d1 @ B).any(); B = B[:, 1:]; return [len(lk), len(tri), len(H.simplices), .5 * np.log(np.abs(w2)).sum(), -.5 * np.linalg.slogdet((d1.T * w2) @ d1 + B @ B.T)[1] + np.linalg.slogdet(B.T @ B)[1]]


def standin():
    v = range(6); Ed, T = list(itertools.combinations(v, 2)), list(itertools.combinations(v, 3)); H = [t for t in itertools.combinations(v, 4) if 0 in t]; d1 = np.zeros((20, 15)); d2 = np.zeros((10, 20)); o = []
    for a, t in enumerate(T): d1[a, [Ed.index((t[0], t[1])), Ed.index((t[1], t[2])), Ed.index((t[0], t[2]))]] = 1, 1, -1
    for a, t in enumerate(H): d2[a, [T.index(t[:i] + t[i + 1:]) for i in range(4)]] = [(-1) ** i for i in range(4)]
    c = [i for i, e in enumerate(Ed) if 0 not in e]
    for sc in (.03, .1, .2, .4, .8, 1.5):
        w = sc * np.exp(np.random.default_rng([207, 1]).normal(0, 1.5, 20)); ex, cnt = D.enum(d2 @ np.diag(1 / w) @ d2.T, 26.); z, k = G.flux_law(w); K = (d1.T * (2 * math.pi * k)) @ d1; o.append(dict(scale=sc, exact=math.log(ex), stand_in=float(z.sum() - .5 * np.linalg.slogdet(np.eye(10) + K[np.ix_(c, c)])[1]), small_charge=float(.5 * np.log(2 * np.pi * w).sum() - .5 * np.linalg.slogdet(2 * np.pi * ((d1.T * w) @ d1)[np.ix_(c, c)])[1]), states=cnt))
    return o


def main():
    Z, Y = np.load(G.OUT / 'site.npz'), np.load(G.OUT / 'link.npz'); o = dict(site=[], link=[])
    for n, k in ((96, 0), (96, 1), (192, 0)): r = next(z for z in Z[f'n{n}'] if z[0] == k); o['site'].append([n, k, float(site(n, k) - (r[2] - 2 * r[3]))])
    for n, k in ((96, 0), (96, 1), (192, 0)): r = next(z for z in Y[f'n{n}'] if z[0] == k); q = link(n, k); o['link'].append([n, k, *(float(a - b) for a, b in zip(q, (r[1], r[2], r[3], r[5], r[7])))])
    o['stand_in'] = standin(); y = {n: (Z[f'n{n}'][:, 2] - 2 * Z[f'n{n}'][:, 3]).mean() - S.photon_smooth(n, .6) for n in S.NS}; dz = {n: (Z[f'n{n}'][:, 2] - 6 * Z[f'n{n}'][:, 3]).mean() - S.photon_smooth(n, .6) + 4 * S.scalar_smooth(n, .6) for n in S.NS}; mt = .36 * (math.log(.36) - 1) / (192 * math.pi ** 2); sol = lambda y, t, a: float(np.linalg.solve([[n ** (1 - i / 2) for i in range(4)] for n in t], [y[n] for n in t])[1] / S.IR + a); q = ((96, 192, 384, 768), (96, 192, 768, 1536), (96, 384, 768, 1536)); o['kappa_no_controls'] = [sol(y, t, -4 * mt) for t in q]; o['kappa_photon_minus_4_scalars'] = [sol(dz, t, -8 * mt) for t in q]
    Y = np.load(G.OUT / 'big.npz'); f = {n: Y[f'n{n}'][:, 4 + G.CH.index(.303)].mean() for n in G.BIG}; o['flux_geometry_no_controls'] = [sol(f, t, 0) for t in ((192, 384, 768, 3072), (192, 768, 1536, 6144), (384, 768, 1536, 6144))]
    (G.OUT / 'recompute.json').write_text(json.dumps(o, indent=1, default=float) + '\n'); [print(k, v) if k != 'stand_in' else [print('  stand-in', x) for x in v] for k, v in o.items()]


if __name__ == '__main__': main()

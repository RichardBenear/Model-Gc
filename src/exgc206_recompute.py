"""EX-GC206, separate path.  Operator: a random tangent frame at each point, four-dimensional gamma matrices, transport as a 4x4 rotation lifted to spin, lift signs fixed by a tree and then
checked round every triangle; full determinant by LU.  Flat-built cells from scipy's Delaunay and hulls (no C++).  Shares the point recipe; 'true' areas and volumes are taken from exgc206.cells
(their own check by random sampling is in EX-GC205).  kappa: exact elimination on size quadruples, and a fit without control quantities."""
import os; os.environ['OPENBLAS_NUM_THREADS'] = '1'
import itertools, json, math
import numpy as np
from scipy.linalg import expm, logm
from scipy.spatial import ConvexHull, Delaunay
import exgc206 as F, exgc206_score as S
P = [np.array(a, complex) for a in ([[0, 1], [1, 0]], [[0, -1j], [1j, 0]], [[1, 0], [0, -1]])]; G4 = np.array([np.kron(P[1], s) for s in P] + [np.kron(P[0], np.eye(2))])


def built(X, R):
    n = len(X); s = np.zeros((n, n)); L = np.ones((n, n))
    for i in range(n):
        k = np.array([j for j in range(n) if j != i]); c = X[k] @ X[i]; B = np.linalg.svd(X[i][None])[2][1:]; t = X[k] @ B.T; t /= np.linalg.norm(t, axis=1)[:, None]; r = R * np.arccos(c); L[i, k] = r; q = r < 4.6; J = k[q]; Y = np.vstack([np.zeros(4), (t * r[:, None])[q]]); T = Delaunay(Y).simplices; T = T[(T == 0).any(1)]; C = np.array([np.linalg.solve(2 * Y[a[a != 0]], (Y[a[a != 0]] ** 2).sum(1)) for a in T])
        for a in np.unique(T[T != 0]): U = np.linalg.svd(Y[a][None])[2][1:]; s[i, J[a - 1]] = ConvexHull(C[(T == a).any(1)] @ U.T, qhull_options='QJ Pp').volume
    s = (s + s.T) / 2; return L, s, (s * L).sum(1) / 8


def lndet(X, s, V, m, r, seed=0):
    n = len(X); rng = np.random.default_rng(seed); E = []
    for x in X: q = np.linalg.qr(np.column_stack([x, rng.normal(size=(5, 4))]))[0]; q = q[:, 1:] if np.linalg.det(np.column_stack([x, q[:, 1:]])) > 0 else q[:, [2, 1, 3, 4]]; E.append(q.T)
    pairs = [(i, j) for i in range(n) for j in range(i + 1, n) if s[i, j] > 0]; U, N = {}, {}
    for i, j in pairs:
        W = np.eye(5) + 2 * np.outer(X[i], X[j]) - np.outer(X[i] + X[j], X[i] + X[j]) / (1 + X[i] @ X[j]); A = np.real(logm(E[i] @ W @ E[j].T)); U[i, j] = expm(sum(.25 * A[a, b] * G4[a] @ G4[b] for a in range(4) for b in range(4))); U[j, i] = U[i, j].conj().T
        for a, b in ((i, j), (j, i)): t = X[b] - (X[a] @ X[b]) * X[a]; N[a, b] = np.einsum('a,abc->bc', E[a] @ (t / np.linalg.norm(t)), G4)
    nb = {i: [j for j in range(n) if s[i, j] > 0] for i in range(n)}; done = {(a, b) for a in range(n) for b in ()}; sg = {}; seen = {0}; st = [0]
    for v in st:                                                                     # signs: tree links +1, others from triangles with two known links
        for u in nb[v]:
            if u not in seen: seen.add(u); st.append(u); sg[v, u] = sg[u, v] = 1
    tri = [(a, b, c) for a, b in pairs for c in nb[a] if c > b and s[b, c] > 0]; hol = {t: np.sign(np.trace(U[t[0], t[1]] @ U[t[1], t[2]] @ U[t[2], t[0]]).real) for t in tri}; go = True
    while go:
        go = False
        for t in tri:
            e = [(t[0], t[1]), (t[1], t[2]), (t[2], t[0])]; k = [q for q in e if q in sg]
            if len(k) == 2: q = next(q for q in e if q not in sg); sg[q] = sg[q[::-1]] = int(hol[t] * sg[k[0]] * sg[k[1]]); go = True
    bad = sum(hol[t] * sg[t[0], t[1]] * sg[t[1], t[2]] * sg[t[2], t[0]] < 0 for t in tri); K = np.zeros((n, 4, n, 4), complex)
    for (a, b), u in U.items(): K[a, :, b] = s[a, b] / 2 * (N[a, b] - r * np.eye(4)) @ u * sg[a, b]
    for a in range(n): K[a, :, a] += (m * V[a] + r / 2 * s[a].sum()) * np.eye(4)
    return float(np.linalg.slogdet(K.reshape(4 * n, 4 * n))[1]), bad, len(tri)


def main():
    Z = np.load(F.OUT / 'sphere.npz'); o = dict(networks=[], kappa={})
    for n, seed in ((96, 0), (192, 1)):
        X = F.points(n, seed); R = (3 * n / (8 * math.pi ** 2)) ** .25; L, s, V = built(X, R); rec = Z[f'n{n}']; rec = rec[rec[:, 0] == seed][0, 1:]; q = dict(n=n)
        for k, r in enumerate((1., .5)): d, bad, nt = lndet(X, s, V, .6, r); q[f'built r={r}'] = d - rec[k]; q['triangles with wrong sign'] = [bad, nt]
        c = F.cells(X, R)[1]['true']; q['true r=1'] = lndet(X, *c, .6, 1., 5)[0] - rec[6]; o['networks'].append(q); print(q, flush=True)
    J = json.loads((F.OUT / 'score.json').read_text())['kappa']; add = .36 * (math.log(.36) - 1) / (96 * math.pi ** 2)
    for k in ('built r1', 'true r1', 'true r0.5'):
        y = dict(zip(S.NS, J[k]['means'])); el = lambda t: float(np.linalg.solve([[n, n ** .5, 1, n ** -.5] for n in t], [y[n] for n in t])[1] / S.IR + add); c0 = 0 if 'built' in k else 6; q = 0 if 'r1' in k else 1
        raw = [Z[f'n{n}'][:, 1 + c0 + q] - 4 * Z[f'n{n}'][:, 6 + c0] for n in S.NS]; ns = np.array(S.NS, float); Y = np.array([v.mean() for v in raw]) - [S.smooth(n) for n in S.NS]; e = np.array([v.std(ddof=1) / len(v) ** .5 for v in raw]); A = np.stack([ns, ns ** .5, ns ** 0, ns ** -.5], 1); w = 1 / e ** 2; C = np.linalg.inv(A.T @ (w[:, None] * A)); o['kappa'][k] = dict(quadruples=[el(t) for t in ((96, 192, 768, 1536), (96, 384, 768, 1536), (192, 384, 768, 1536))], no_controls=[float((C @ A.T @ (w * Y))[1] / S.IR + add), float(C[1, 1] ** .5 / S.IR)])
    D = np.load(F.OUT / 'exact_shift.npz'); o['exact_cells_shift'] = {}
    for q, name in enumerate(('r1', 'r0.5', 'scalar', 'ln V')): y = {n: D[f'n{n}'][:, q].mean() for n in S.NS}; o['exact_cells_shift'][name] = [float(np.linalg.solve([[n ** .5, 1, n ** -.5] for n in t], [y[n] for n in t])[0] / S.IR) for t in ((96, 384, 1536), (192, 384, 768), (192, 768, 1536), (384, 768, 1536))]
    import exgc206_exact as E  # link areas by random sampling: share of the sphere within delta R of each boundary between a point's nearest and second-nearest network points
    g = np.random.default_rng(7); n = 96; X = F.points(n, 3); R = (3 * n / (8 * np.pi ** 2)) ** .25; _, s, _ = E.cells(X, R); X = X / np.linalg.norm(X, axis=1)[:, None]; W = (.02, .01, .005); A = np.zeros((3, n, n)); T = 0
    for _ in range(120):
        y = g.normal(size=(100000, 5)); y /= np.linalg.norm(y, axis=1)[:, None]; d = y @ X.T; k = np.argpartition(-d, 1, axis=1)[:, :2]; i, j = k.T; r = np.arange(len(y)); q = abs(d[r, i] - d[r, j]) / np.linalg.norm(X[i] - X[j], axis=1); T += len(y)
        for m, de in enumerate(W): np.add.at(A[m], (i[q < de], j[q < de]), 1)
    A = np.array([(a + a.T) * n / T / (2 * de * R) for a, de in zip(A, W)]); t = A.sum((1, 2)) / s.sum(); u = np.triu_indices(n, 1)  # strips overlap at the corners of a boundary, a loss proportional to their width: extrapolate to zero width
    o['areas_by_sampling'] = dict(strip_half_width=W, total_ratio=t.tolist(), counting_error=[(s.sum() * de * R * T / n) ** -.5 for de in W], zero_width=[2 * t[1] - t[0], 2 * t[2] - t[1]], correlation=np.corrcoef(A[1][u], s[u])[0, 1], area_on_unlinked_pairs=A[1][s == 0].sum() / A[1].sum()); print(o['areas_by_sampling'])
    print(json.dumps({k: o[k] for k in ('kappa', 'exact_cells_shift')}, indent=1)); (F.OUT / "recompute.json").write_text(json.dumps(o, indent=1, default=float) + '\n')


if __name__ == '__main__': main()

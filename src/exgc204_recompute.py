"""EX-GC204, separate path (imports nothing from exgc204.py; shares only the seeds).  (1) cell volumes, link and triangle weights from qhull's Voronoi polytopes, not signed distances;
the angle determinant from K + B B^T (B = whole-number generators of the free directions), no tree.  (2) flux identity by exact fractions.  (3) curvature coefficient by a closed form."""
import os
for _k in ('OMP_NUM_THREADS', 'OPENBLAS_NUM_THREADS'): os.environ.setdefault(_k, '1')
import itertools, json, math
from fractions import Fraction as Q
from pathlib import Path
import numpy as np
from scipy.spatial import ConvexHull, Voronoi
OUT = Path(__file__).resolve().parents[1] / 'results/EX-GC204'


def network(L, seed):
    r = np.random.default_rng([204, seed]); X = r.random((r.poisson(L ** 4), 4)) * L; n = len(X); S = [np.array(s) for s in itertools.product((0, -1, 1), repeat=4)]; P = np.concatenate([X + s * L for s in S]); keep = np.all((P > -2.6) & (P < L + 2.6), 1); pid = np.tile(np.arange(n), 81)[keep]; im = np.repeat(S, n, 0)[keep]; P = P[keep]
    v = Voronoi(P, qhull_options='Qbb Qc Qz Q12'); C = v.vertices; V = np.array([ConvexHull(C[v.regions[v.point_region[i]]]).volume for i in range(n)])
    def flat(p, k): q = p - p.mean(0); U = np.linalg.svd(q, full_matrices=False)[2][:k]; return ConvexHull(q @ U.T, qhull_options='QJ').volume
    links, w1 = {}, []; cells = [set(v.regions[k]) for k in v.point_region]; R = []
    def key(a, b):
        A, B = (pid[a], *im[a]), (pid[b], *im[b]); sg = 1
        if (A[0], A[1:]) > (B[0], B[1:]): A, B, sg = B, A, -1
        return (int(A[0]), int(B[0]), *(int(B[k] - A[k]) for k in range(1, 5))), sg
    nb = {}
    for (a, b), rv in zip(v.ridge_points, v.ridge_vertices): nb.setdefault(a, set()).add(b); nb.setdefault(b, set()).add(a); R.append((a, b, rv))
    for a, b, rv in R:
        if a >= n and b >= n: continue
        k, _ = key(a, b)
        if k not in links: links[k] = len(links); w1.append(flat(C[rv], 3) / np.linalg.norm(P[a] - P[b]))
    tri, rows, w2 = set(), [], []
    for a in range(n):
        for b, c in itertools.combinations(sorted(nb[a]), 2):
            if c not in nb[b]: continue
            m = cells[a] & cells[b] & cells[c]
            if len(m) < 3: continue
            o = sorted([a, b, c], key=lambda t: (pid[t], tuple(im[t]))); T = tuple((int(pid[t]), *(int(x) for x in im[t] - im[o[0]])) for t in o)
            if T in tri: continue
            tri.add(T); e, f = P[o[1]] - P[o[0]], P[o[2]] - P[o[0]]; w2.append(flat(C[list(m)], 2) / (.5 * math.sqrt(e @ e * (f @ f) - (e @ f) ** 2))); rows.append([(links[k], s * g) for (k, s), g in ((key(o[0], o[1]), 1), (key(o[1], o[2]), 1), (key(o[0], o[2]), -1))])
    n1 = len(links); D = np.zeros((n1, n + 3)); E = np.array(sorted(links, key=links.get)); D[np.arange(n1), E[:, 0]] -= 1; mask = np.ones((n1, n)); G = np.zeros((n1, n)); np.add.at(G, (np.arange(n1), E[:, 0]), -1); np.add.at(G, (np.arange(n1), E[:, 1]), 1); B = np.hstack([G[:, 1:], E[:, 2:]]).astype(float)
    F = np.zeros((len(rows), n1)); [F.__setitem__((i, j), F[i, j] + s) for i, r_ in enumerate(rows) for j, s in r_]; assert not (F @ B).any()
    w1, w2 = np.array(w1), np.array(w2); K = (F * w2[:, None]).T @ F; angle = -.5 * np.linalg.slogdet(K + B @ B.T)[1] + np.linalg.slogdet(B.T @ B)[1]
    H = np.linalg.solve(np.linalg.cholesky(B.T @ (w1[:, None] * B)), np.eye(B.shape[1])); return dict(L=L, seed=seed, N0=n, N1=n1, N2=len(rows), angle=float(angle), half_sum_ln_w1=float(.5 * np.log(w1).sum()), half_sum_ln_V=float(.5 * np.log(V).sum()), min_dual=[float(w1.min()), float(w2.min())])


def det(M):
    M = [r[:] for r in M]; d = Q(1)
    for i in range(len(M)):
        p = next(r for r in range(i, len(M)) if M[r][i] != 0)
        if p != i: M[i], M[p] = M[p], M[i]; d = -d
        d *= M[i][i]
        for r in range(i + 1, len(M)):
            f = M[r][i] / M[i][i]
            if f: M[r] = [x - f * y for x, y in zip(M[r], M[i])]
    return d


def flux():
    """det(Gram matrix of whole-number fluxes) x prod w2 = det(K without the links at vertex 0), exactly"""
    E, T, H = (list(itertools.combinations(range(6), k)) for k in (2, 3, 4)); H = [h for h in H if 0 in h]; r = np.random.default_rng(1); w = [Q(int(a), int(b)) for a, b in r.integers(1, 30, (20, 2))]; bd = lambda c, S: {S.index(c[:i] + c[i + 1:]): (-1) ** i for i in range(len(c))}
    d2 = [bd(h, T) for h in H]; d1 = [bd(t, E) for t in T]; G = [[sum((a[t] * b[t] / w[t] for t in a if t in b), Q(0)) for b in d2] for a in d2]; c = [i for i, e in enumerate(E) if 0 not in e]; K = [[sum((w[t] * r_[i] * r_[j] for t, r_ in enumerate(d1) if i in r_ and j in r_), Q(0)) for j in c] for i in c]; return det(G) * math.prod(w) == det(K)


def main():
    A = json.loads((OUT / 'identity.json').read_text()); o = dict(networks=[], flux_identity_exact=flux())
    for a in A[:2]: b = network(a['L'], a['seed']); b['difference_from_main'] = {k: b[k] - a[k] for k in ('N0', 'N1', 'N2', 'angle', 'half_sum_ln_w1', 'half_sum_ln_V')}; o['networks'].append(b); print(b, flush=True)
    c = math.factorial(15) / (2 ** 15 * math.factorial(7) ** 2); lead = c * 128 / 60 * 3 / .75 ** 4; nxt = -c * 128 / 60 * math.gamma(4.5) * .75 ** -4.5; o['sphere'] = dict(lead=lead, sqrt_n=nxt, c4=nxt / (12 * math.sqrt(8 * math.pi ** 2 / 3))); print(o['flux_identity_exact'], o['sphere']); (OUT / 'recompute.json').write_text(json.dumps(o, indent=1) + '\n')


if __name__ == '__main__': main()

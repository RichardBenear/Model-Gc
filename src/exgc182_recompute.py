"""EX-GC182 recompute through different routes (grid and random_s0, cross polarisation, n = 1, 2):
(1) per-tet metric applied by mapping each tet's vertices with A = g^(1/2) (about its centroid) and assembling the plain
    flat P1 stiffness of the mapped tet (equivalent for a constant metric per tet), instead of vol sqrt(g) grad g^-1 grad;
(2) E0 from the generalised symmetric eigenproblem (K + m^2 M) v = w M v (scipy.linalg.eigh), instead of W;
(3) eps = 0.01 instead of 0.02 (checks the eps^2 scaling of E2);
(4) flat Kuhn-tet grid stiffness compared with the 7-point Laplacian.
python src/exgc182_recompute.py -> results/EX-GC182/EX-GC182_recompute.json"""
import os
for k in ('OMP_NUM_THREADS', 'OPENBLAS_NUM_THREADS', 'MKL_NUM_THREADS'): os.environ[k] = '1'
import json, importlib.util
from pathlib import Path
import numpy as np
from scipy.linalg import eigh, sqrtm
sp = importlib.util.spec_from_file_location('g', 'src/exgc182.py'); G = importlib.util.module_from_spec(sp); sp.loader.exec_module(G)
rec = json.loads(Path('results/EX-GC182/EX-GC182_results.json').read_text()); pl = rec['plan']; L, m = pl['L'], pl['m']

def E0b(n, P, T, eps, f, k):
    cen = P.mean(axis=1); ph = np.ones(len(cen)) if f == 'uni' else (np.cos if f == 'cos' else np.sin)(k * cen[:, 2])
    K = np.zeros((n, n)); M = np.zeros(n)
    for t in range(len(P)):
        gm = np.eye(3); gm[0, 1] = gm[1, 0] = eps * ph[t]; A = np.real(sqrtm(gm))
        Q = (P[t] - cen[t]) @ A.T; E = Q[1:] - Q[0]; vol = abs(np.linalg.det(E)) / 6; Gi = np.linalg.inv(E)
        g = np.concatenate([-Gi.sum(axis=1, keepdims=True), Gi], axis=1)
        K[np.ix_(T[t], T[t])] += vol * g.T @ g; M[T[t]] += vol / 4
    w = eigh(K + m * m * np.diag(M), np.diag(M), eigvals_only=True); return 0.5 * np.sqrt(np.clip(w, 0, None)).sum()

out = {}
for key in ('grid', 'random_s0'):
    if key == 'grid': x, P, T = G.periodic_grid(L)
    else: x, P, T = G.periodic_random(L, rec['runs'][key]['seed'])
    n = len(x); e0 = E0b(n, P, T, 0.0, 'uni', 0); res = {}
    for eps in (0.02, 0.01):
        E2 = lambda f, k: (E0b(n, P, T, eps, f, k) + E0b(n, P, T, -eps, f, k) - 2 * e0) / 2
        u = E2('uni', 0); d = {}
        for nn in (1, 2):
            k = 2 * np.pi * nn / L; d[str(nn)] = (E2('cos', k) + E2('sin', k) - u) / eps ** 2
        res[str(eps)] = dict(P1_over_eps2=d['1'], P2_over_eps2=d['2'], uni_over_eps2=u / eps ** 2)
    rr = rec['runs'][key]['cross']
    res['record'] = dict(P1_over_eps2=rr['1']['P'] / pl['eps'] ** 2, P2_over_eps2=rr['2']['P'] / pl['eps'] ** 2, uni_over_eps2=rr['uni'] / pl['eps'] ** 2)
    res['rel_0.02'] = {q: res['0.02'][q] / res['record'][q] - 1 for q in res['record']}
    res['rel_0.01_vs_0.02'] = {q: res['0.01'][q] / res['0.02'][q] - 1 for q in res['record']}
    out[key] = res
x, P, T = G.periodic_grid(8); vol, grad, cen = G.prep(P); n = len(x)
loc = np.einsum('tia,tib->tab', grad, grad) * vol[:, None, None]; K = np.zeros((n, n))
for a in range(4):
    for b in range(4): np.add.at(K, (T[:, a], T[:, b]), loc[:, a, b])
L7 = np.zeros((n, n)); idx = lambda p: (p[0] % 8) * 64 + (p[1] % 8) * 8 + p[2] % 8
for p in x.astype(int):
    for d in np.eye(3, dtype=int): i, j = idx(p), idx(p + d); L7[i, i] += 1; L7[j, j] += 1; L7[i, j] -= 1; L7[j, i] -= 1
out['kuhn_vs_7point_maxdiff'] = float(np.abs(K - L7).max())
Path('results/EX-GC182/EX-GC182_recompute.json').write_text(json.dumps(out, indent=1) + '\n'); print(json.dumps(out, indent=1))

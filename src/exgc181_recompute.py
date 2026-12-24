"""EX-GC181 recompute through different routes, on the grid at R 8 and the first random sample at R 8 (R 10 was dropped: the non-symmetric eigensolver took over 10 minutes):
(1) the P1 stiffness rebuilt edge by edge with the cotangent-type formula K_ij = -sum over tets sharing edge ij of
    (l_kl / 6) cot(theta_kl)  (theta_kl = dihedral angle at the opposite edge kl), diagonal = -row sum;
(2) X and P from scipy.linalg.sqrtm instead of an eigendecomposition;
(3) entropy from the symplectic eigenvalues of i Omega Gamma_A for Gamma_A = diag(X_A, P_A), instead of sqrt(X_A P_A).
python src/exgc181_recompute.py -> results/EX-GC181/EX-GC181_recompute.json"""
import os
for k in ('OMP_NUM_THREADS', 'OPENBLAS_NUM_THREADS', 'MKL_NUM_THREADS'): os.environ[k] = '1'
import json, importlib.util
from pathlib import Path
import numpy as np
from scipy.linalg import sqrtm, eigvals
from scipy.spatial import Delaunay
sp = importlib.util.spec_from_file_location('g', 'src/exgc181.py'); G = importlib.util.module_from_spec(sp); sp.loader.exec_module(G)
rec = json.loads(Path('results/EX-GC181/EX-GC181_results.json').read_text())

def cot_stiffness(x):
    T = Delaunay(x).simplices; n = len(x); K = np.zeros((n, n)); M = np.zeros(n)
    for t in T:
        P = x[t]; vol = abs(np.linalg.det(P[1:] - P[0])) / 6
        if vol < 1e-12: continue
        M[t] += vol / 4
        for i in range(4):
            for j in range(i + 1, 4):
                k, l = [a for a in range(4) if a not in (i, j)]
                e = P[l] - P[k]; ni = np.cross(P[k] - P[i], P[l] - P[i]); nj = np.cross(P[k] - P[j], P[l] - P[j])
                c = np.dot(ni, nj) / (np.linalg.norm(ni) * np.linalg.norm(nj)); s = np.sqrt(max(1 - c * c, 0))
                w = np.linalg.norm(e) / 6 * c / s; K[t[i], t[j]] -= w; K[t[j], t[i]] -= w
    K[np.diag_indices(n)] = -K.sum(axis=1); return K, M

def ent2(x, K, M, m, nv):
    s = 1 / np.sqrt(M); W = s[:, None] * (K + m * m * np.diag(M)) * s[None, :]
    R = np.real(sqrtm(W)); P = R / 2; X = np.linalg.inv(R) / 2; A = (x @ nv) < 0; nA = A.sum()
    Gm = np.zeros((2 * nA, 2 * nA)); Gm[:nA, :nA] = X[np.ix_(A, A)]; Gm[nA:, nA:] = P[np.ix_(A, A)]
    Om = np.block([[np.zeros((nA, nA)), np.eye(nA)], [-np.eye(nA), np.zeros((nA, nA))]])
    nu = np.sort(np.abs(eigvals(1j * Om @ Gm).real))[::2]; nu = np.clip(nu, 0.5, None); a, b = nu + .5, nu - .5
    return float(np.sum(a * np.log(a) - np.where(b > 0, b * np.log(np.where(b > 0, b, 1)), 0)))

m = rec['plan']['m']; out = {}
x, K, M = G.grid_ball(8)
out['grid_R8'] = {k: dict(recompute=ent2(x, K, M, m, nv), record=rec['grid']['8']['S'][k]) for k, nv in G.NORMALS.items()}
for key in ('R8_s0',):
    r = rec['random'][key]; x = G.random_ball(r['R'], r['seed']); K, M = cot_stiffness(x); K1, M1 = G.fem(x)
    out[key] = dict(stiffness_max_diff=float(np.abs(K - K1).max()),
                    S={k: dict(recompute=ent2(x, K, M, m, nv), record=r['S'][k]) for k, nv in G.NORMALS.items()})
for v in out.values():
    for d in (v.get('S', v)).values(): d['rel'] = d['recompute'] / d['record'] - 1
Path('results/EX-GC181/EX-GC181_recompute.json').write_text(json.dumps(out, indent=1) + '\n'); print(json.dumps(out, indent=1))

"""EX-GC197 (exploratory; EX-GC195 gate B): reflection positivity of the averaged 1+1 random network, and the split of the
scale term into the particles' positive inertia and a contact term.  CVM, our construction.  Network engine: src/exgc196.py.
python src/exgc197.py flat [samples] | mass [samples]     Forecasts: explore/LOG.md row."""
import os
for k in ('OMP_NUM_THREADS', 'OPENBLAS_NUM_THREADS', 'MKL_NUM_THREADS'): os.environ[k] = '1'
import sys, time, json
from pathlib import Path
from multiprocessing import Pool
import numpy as np, scipy.sparse as sp
from scipy.sparse.linalg import splu
import exgc196 as e
OUT = Path('results/EX-GC197'); NF, MS, H, NB = 900, (.2, .4), .5, 29          # flat arm: bins centred on 0, .5, ... 14
OPT = dict(permc_spec='MMD_AT_PLUS_A', diag_pivot_thresh=0., options=dict(SymmetricMode=True))
def system(P, B, eps, n):
    i, j, w, A, T, *_ = e.intrinsic(P, B, eps, n); N = len(P); W = sp.csr_matrix((np.r_[w, w], (np.r_[i, j], np.r_[j, i])), shape=(N, N)); d = np.asarray(W.sum(1)).ravel()
    return W, d, np.bincount(T.ravel(), np.repeat(A / 3, 3), N)
def flat(s):
    """C[mass, momentum, |t| bin] (pairs i != j, both axes used as time, divided by box area) and Pi[mass, momentum]"""
    P, B = e.points(np.random.default_rng([197, 1, s]).random((NF, 2)), 0, 1); W, d, v = system(P, B, 0, 1); C = np.zeros((2, 4, NB)); Pi = np.zeros((2, 4)); K = np.diag(d) - W.toarray()
    D = [(lambda x: x - B * np.round(x / B))(P[:, None, a] - P[None, :, a]) for a in (0, 1)]; ph = [np.exp(2j * np.pi * np.outer(P[:, a], np.arange(4)) / B) for a in (0, 1)]
    ix = []
    for a in (0, 1): b = np.rint(np.abs(D[a]) / H).astype(int); np.fill_diagonal(b, NB); ix.append(np.minimum(b, NB).ravel())
    cs = [[(ph[1 - a][:, None, j] * ph[1 - a][None, :, j].conj()).real for j in range(4)] for a in (0, 1)]
    for q, m in enumerate(MS):
        G = np.linalg.inv(K + m * m * np.diag(v))
        for j in range(4):
            for a in (0, 1): C[q, j] += np.bincount(ix[a], (G * cs[a][j]).ravel(), NB + 1)[:NB] / (2 * B * B)
            z = v[:, None] * ph[0][:, j:j + 1]; Pi[q, j] = ((z.conj().T @ (G * G) @ z).real[0, 0] + (lambda z: (z.conj().T @ (G * G) @ z).real[0, 0])(v[:, None] * ph[1][:, j:j + 1])) / (2 * B * B)
    C[:, :, 1:] /= 2; return C, Pi                                              # +t and -t are folded together
EPS, NM, N2, RAT = .5, 4000, 2, (.5, 1., 2., 4.)
def mass(s):
    u = np.random.default_rng([197, 2, s]).random((NM, 2)); r = []; k = 2 * np.pi * N2 / e.points(u[:2], EPS, N2)[1] * np.sqrt(2 / NM)
    for ep in (0, EPS):
        P, B = e.points(u, ep, N2); W, d, v = system(P, B, ep, N2); K = (sp.diags(d) - W).tocsc(); R = sp.diags(d ** -.5); S = (R @ W @ R).tocsr(); S2 = S @ S; S3 = S2 @ S; dot = lambda X, Y: X.multiply(Y).sum(); ld = lambda X: .5 * np.log(np.abs(splu(X.tocsc(), **OPT).U.diagonal())).sum()
        r.append([ld(K[1:, 1:])] + [ld(K + (x * k) ** 2 * sp.diags(v)) for x in RAT] + [.5 * np.log(d).sum(), dot(S, S), dot(S2, S), dot(S2, S2), dot(S3, S2), dot(S3, S3)])
    return np.array(r[1]) - np.array(r[0])
def main(what, S):
    OUT.mkdir(parents=True, exist_ok=True); t = time.time()
    with Pool(4) as p:
        if what == 'flat':
            r = p.map(flat, range(S), chunksize=10); bl = np.array_split(np.arange(S), 100); np.savez_compressed(OUT / 'flat.npz', C=np.array([np.mean([r[i][0] for i in b], 0) for b in bl]), Pi=np.array([np.mean([r[i][1] for i in b], 0) for b in bl]), S=S)
        else: np.savez_compressed(OUT / 'mass.npz', d=np.array(p.map(mass, range(S), chunksize=10)).astype(np.float32), S=S)
    print(what, S, 'wall', round(time.time() - t, 1), 'core-h', round(4 * (time.time() - t) / 3600, 3))
if __name__ == '__main__': main(sys.argv[1], int(sys.argv[2]))

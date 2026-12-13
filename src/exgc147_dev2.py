"""EX-GC147 development: probe-noise reduction by graph colouring (distance-r probing with spin dilution) vs plain
random probes, PV-combined TT second derivative, exact reference from LU logdet finite differences.  CVM, our
construction.  Usage: python src/exgc147_dev2.py L kind n delta seed nplain rlist"""
import os
for _k in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS"): os.environ[_k] = "1"
import sys, json, time
from pathlib import Path
ROOT = Path(__file__).resolve().parents[1]; sys.path.insert(0, str(ROOT / 'src'))
import numpy as np, scipy.sparse as sp, scipy.sparse.linalg as sl
import exgc137 as A, exgc147_dev as D


def colours(C, r):
    n = C.N; Adj = sp.coo_matrix((np.ones(len(C.i)), (C.i, C.j)), shape=(n, n)); Adj = ((Adj + Adj.T) > 0).astype(np.int32).tocsr()
    R = sp.eye(n, dtype=np.int32, format='csr'); P = R.copy()
    for _ in range(r): P = ((P @ (Adj + R)) > 0).astype(np.int32)
    col = -np.ones(n, int)
    for v in np.argsort(-np.diff(P.indptr)):
        used = set(col[P.indices[P.indptr[v]:P.indptr[v + 1]]]); c = 0
        while c in used: c += 1
        col[v] = c
    return col


def est(lus, K1s, K2s, Z):
    q = 0.0
    for (m, c), lu, K1, K2 in zip(D.PV, lus, K1s, K2s):
        y = lu.solve(Z, trans='H'); x = lu.solve(np.asarray(K1 @ Z))
        q = q + c * np.real(np.sum(y.conj() * np.asarray(K2 @ Z), 0) - np.sum(y.conj() * np.asarray(K1 @ x), 0))
    return q


def main(L, kind, n, dl, seed, npl, rl):
    Cs, T = D.builds(L, kind, n, dl, seed); C0 = Cs[0.0]; res = dict(L=L, kind=kind, n=n, seed=seed, N=C0.N, build_s=T); fd = 0.0
    lus, K1s, K2s = [], [], []
    for m, c in D.PV:
        K0, Kp, Km = (Cs[e].operator(m) for e in (0.0, dl, -dl))
        F = [A.logdet(K) for K in (K0, Kp, Km)]; fd += c * (F[1] + F[2] - 2 * F[0]) / dl ** 2
        lus.append(sl.splu(K0.tocsc(), permc_spec='COLAMD')); K1s.append((Kp - Km) / (2 * dl)); K2s.append((Kp + Km - 2 * K0) / dl ** 2)
    res['exact_PV'] = fd; M4 = 4 * C0.N; rng = np.random.default_rng(seed + 7)
    t0 = time.process_time(); Z = (rng.integers(0, 2, (M4, npl)) * 2 - 1).astype(complex); q = est(lus, K1s, K2s, Z)
    res['plain'] = dict(n=npl, mean=float(q.mean()), sd_per_probe=float(q.std(ddof=1)), s=time.process_time() - t0)
    for r in rl:
        col = colours(C0, r); nc = int(col.max() + 1); reps = []
        for rep in range(4):
            Z = np.zeros((M4, 4 * nc), complex); ph = rng.integers(0, 2, C0.N) * 2 - 1.0
            for s in range(4): Z[4 * np.arange(C0.N) + s, 4 * col + s] = ph
            reps.append(float(est(lus, K1s, K2s, Z).sum()))
        res[f'colour_r{r}'] = dict(ncol=nc, solves_per_estimate=8 * 4 * nc, reps=reps, sd=float(np.std(reps, ddof=1)), err=float(np.mean(reps) - fd))
        print(r, res[f'colour_r{r}'], flush=True)
    print(json.dumps(res, indent=1)); (ROOT / 'results/EX-GC147/dev' / f'dev2_L{L}_{kind}_n{n}_s{seed}.json').write_text(json.dumps(res, indent=1) + '\n')


if __name__ == '__main__':
    a = sys.argv[1:]; main(int(a[0]), a[1], int(a[2]), float(a[3]), int(a[4]), int(a[5]), [int(x) for x in a[6].split(',')])

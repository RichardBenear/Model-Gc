"""EX-GC147 development (not a registered run): linear-response second derivative of ln|det K| for a wavelike metric
on the 4D exact-geodesic random spinor substrate (exgc139), exact (dense) vs stochastic (probe vectors).  CVM, our
construction.  Usage: python src/exgc147_dev.py L kind n delta nprobe seed"""
import os
for _k in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS"): os.environ[_k] = "1"
import sys, json, time
from pathlib import Path
ROOT = Path(__file__).resolve().parents[1]; sys.path.insert(0, str(ROOT / 'src'))
import numpy as np, scipy.sparse.linalg as sl
import exgc137 as A, exgc137b as B, exgc139 as N
PV = [(0.3, 1.0), (0.6, -2.0), (0.9, 9 / 7), (1.2, -2 / 7)]; d = 4


def builds(L, kind, n, dl, seed):
    rng = np.random.default_rng(seed); Y = rng.random((rng.poisson(L ** d), d)) * L; out = {}; T = {}
    for e in (0.0, dl, -dl):
        met = B.Metric(kind, eps=e, L=L, d=d, n=n); t0 = time.process_time(); out[e] = N.Curved(met.remap(Y), met, L); T[e] = time.process_time() - t0
    return out, T


def main(L, kind, n, dl, npr, seed):
    C, T = builds(L, kind, n, dl, seed); res = dict(L=L, kind=kind, n=n, delta=dl, seed=seed, N=C[0.0].N, build_s=T,
                                                    E={str(e): len(C[e].l) for e in C}, inc={str(e): C[e].incomplete for e in C})
    rng = np.random.default_rng(seed + 1); M4 = 4 * C[0.0].N
    Z = (rng.integers(0, 2, (M4, npr)) * 2 - 1) + 1j * (rng.integers(0, 2, (M4, npr)) * 2 - 1); Z /= np.sqrt(2)
    fd, tr, st = {}, {}, {}; tsol = 0.0
    for m, c in PV:
        K0, Kp, Km = (C[e].operator(m) for e in (0.0, dl, -dl))
        F = {e: A.logdet(C[e].operator(m)) for e in (0.0, dl, -dl)}
        fd[m] = (F[dl] + F[-dl] - 2 * F[0.0]) / dl ** 2
        K1 = (Kp - Km) / (2 * dl); K2 = (Kp + Km - 2 * K0) / dl ** 2
        t0 = time.process_time(); lu = sl.splu(K0.tocsc(), permc_spec='COLAMD')
        if M4 <= 8000:
            Ki = lu.solve(np.eye(M4, dtype=complex)); tr[m] = float(np.real(np.trace(Ki @ K2.toarray()) - np.trace(Ki @ (K1 @ Ki) @ K1.toarray())))
        a = lu.solve(Z); b = lu.solve(np.asarray(K1 @ lu.solve(np.asarray(K1 @ Z))))
        q = np.real(np.sum(Z.conj() * np.asarray(K2 @ a), 0) - np.sum(Z.conj() * b, 0)); st[m] = q; tsol += time.process_time() - t0
    res['fd'] = {str(m): fd[m] for m in fd}; res['trace'] = {str(m): tr.get(m) for m in fd}
    res['fd_PV'] = sum(c * fd[m] for m, c in PV); res['trace_PV'] = sum(c * tr[m] for m, c in PV) if tr else None
    q = sum(c * st[m] for m, c in PV); res['stoch_PV_mean'] = float(q.mean()); res['stoch_PV_sd_per_probe'] = float(q.std(ddof=1))
    res['stoch_m_sd_per_probe'] = {str(m): float(st[m].std(ddof=1)) for m in st}; res['stoch_m_mean'] = {str(m): float(st[m].mean()) for m in st}
    res['solve_s'] = tsol; print(json.dumps(res, indent=1))
    (ROOT / 'results/EX-GC147/dev' / f'dev_L{L}_{kind}_n{n}_d{dl}_s{seed}.json').write_text(json.dumps(res, indent=1) + '\n')


if __name__ == '__main__':
    a = sys.argv[1:]; main(int(a[0]), a[1], int(a[2]), float(a[3]), int(a[4]), int(a[5]))

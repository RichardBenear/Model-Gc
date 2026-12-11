"""EX-GC136 separate recompute: sparse-LU log-determinants on rebuilt operators (10% subsample of torus records,
compared record by record), dense SVD for one N 1000 sphere sample, universal values by a numpy q-series product
formula, bootstrap / 10%-trimmed statistics for T1, T2. Shared: operator construction in exgc136.py."""
import os
for _k in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS"): os.environ[_k] = "1"
import json, sys
from pathlib import Path
ROOT = Path(__file__).resolve().parents[1]; sys.path.insert(0, str(ROOT / 'src'))
import numpy as np, scipy.sparse as sp, scipy.sparse.linalg as sl, exgc136 as G, exgc136_run as D
from scipy.stats import trim_mean
REC = ROOT / 'results/EX-GC136/records'; PV = D.PV


def univ_np(e):
    def lz(t):
        q = np.exp(-np.pi * t); n = np.arange(1, 400)
        th3 = np.prod((1 - q ** (2 * n)) * (1 + q ** (2 * n - 1)) ** 2)          # Jacobi triple product
        lneta = -np.pi * t / 12 + np.sum(np.log(1 - q ** (2 * n)))
        return 2 * (np.log(th3) - lneta)
    return lz(np.exp(-2 * e)) - lz(1.0)


def splu_logdet(T, m):
    A = (G.build_sparse(T, 1.0) + sp.diags(m * np.repeat(T.A, 2))).tocsc(); lu = sl.splu(A)
    return float(np.sum(np.log(np.abs(lu.U.diagonal()))))


def main():
    out = dict(universal={e: univ_np(e) for e in (0.15, 0.3)}); diffs = []
    for L in (24, 32):
        for s in range(0, D.NS, 10):
            r = json.loads((REC / D.name(('tor', L, s))).read_text())
            rng = np.random.default_rng(136100000 + 1000 * L + s); n = rng.poisson(L * L); u = rng.random((n, 2))
            for e in (0.3, -0.3, 0.0):
                T = G.Torus(u, L * np.diag([np.exp(e), np.exp(-e)]))
                for m, _ in PV: diffs.append(abs(splu_logdet(T, m) - r['F'][str(e)][str(m)]))
    out['logdet_max_abs_diff'] = float(max(diffs))
    S = G.Sphere(1000, np.random.default_rng(136000 + 10 * 1000 + 0)); S.fix_spin(S.omega)
    a = np.repeat(S.A, 2) ** -0.5; M, W = S.build(1.0); sv = np.sort(np.linalg.svd(a[:, None] * (M + W) * a[None, :], compute_uv=False))
    r = json.loads((REC / D.name(('sph', 1000, 0))).read_text()); out['sphere_sv_max_diff'] = float(np.abs(sv[:40] - np.array(r['wilson'])).max())
    Fb = lambda F, e: sum(c * F[str(e)][str(m)] for m, c in PV); stats = {}
    for L in (24, 32):
        rs = [json.loads((REC / D.name(('tor', L, s))).read_text()) for s in range(D.NS)]
        for e in (0.15, 0.3):
            d = np.array([0.5 * (Fb(x['F'], e) + Fb(x['F'], -e)) - Fb(x['F'], 0.0) for x in rs]); rng = np.random.default_rng(7)
            bs = [rng.choice(d, len(d)).mean() for _ in range(2000)]
            stats[f'{L}_{e}'] = dict(mean=float(d.mean()), boot_se=float(np.std(bs)), trimmed=float(trim_mean(d, 0.1)), dev=float(d.mean() - out['universal'][e]))
    out['stats'] = stats; json.dump(out, open(ROOT / 'results/EX-GC136/EX-GC136_recompute.json', 'w'), indent=1, default=str); return out


if __name__ == '__main__':
    print(json.dumps(main(), indent=1, default=str))

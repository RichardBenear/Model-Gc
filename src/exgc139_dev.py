"""EX-GC139 dev check (seeds 139700000+): GC138 L12 n1 eps 0.5 point (tt1, conf1) with the exact-geodesic engine."""
import os, sys, json, time
from pathlib import Path
from multiprocessing import Pool
ROOT = Path(__file__).resolve().parents[1]; sys.path.insert(0, str(ROOT / 'src'))
import numpy as np, exgc137 as A, exgc137b as B, exgc139 as N
MS = (0.3, 0.6, 0.9, 1.2); OUT = ROOT / 'results/EX-GC139/dev'


def job(j):
    L, n, s = j; t0 = time.process_time(); rng = np.random.default_rng(139700000 + 1000 * L + 10 * n + s); X = rng.random((rng.poisson(L ** 3), 3)) * L; out = {}
    for k, e in [('flat', 0.0), ('tt1', 0.5), ('tt1', -0.5), ('conf1', 0.5), ('conf1', -0.5)]:
        met = B.Metric(k, eps=e, L=L, d=3, n=n); C = N.Curved(met.remap(X), met, L)
        out['0' if k == 'flat' else f'{k}_{e}'] = dict(F={str(m): A.logdet(C.operator(m)) for m in MS}, inc=C.incomplete, res=C.shoot_res, one=C.onesided)
    return dict(L=L, n=n, s=s, out=out, cpu_s=time.process_time() - t0)


if __name__ == '__main__':
    OUT.mkdir(parents=True, exist_ok=True); L, n, ns = int(sys.argv[1]), int(sys.argv[2]), int(sys.argv[3])
    with Pool(4) as p:
        for r in p.imap_unordered(job, [(L, n, s) for s in range(ns)]):
            (OUT / f"L{L}_n{n}_{r['s']:03d}.json").write_text(json.dumps(r)); print(r['s'], '%.0f' % r['cpu_s'], flush=True)

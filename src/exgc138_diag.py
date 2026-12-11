"""EX-GC138 POST HOC diagnostic (not scored): longitudinal pure-gauge test (x2 -> x2 + (eps/k) sin k x2), the
point remap used by the conformal channel. Seeds 138800000+s.  -> results/EX-GC138/diag/"""
import os
for _k in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS"): os.environ[_k] = "1"
import sys, json, time
from pathlib import Path
from multiprocessing import Pool
ROOT = Path(__file__).resolve().parents[1]; sys.path.insert(0, str(ROOT / 'src'))
import numpy as np, exgc137 as A, exgc137b as B
MS = (0.3, 0.6, 0.9, 1.2); OUT = ROOT / 'results/EX-GC138/diag'


def job(s):
    t0 = time.process_time(); L = 12; rng = np.random.default_rng(138800000 + s); Yf = rng.random((rng.poisson(L ** 3), 3)) * L; out = {}
    for e in (0.5, -0.5):
        met = B.Metric('gaugez', eps=e, L=L, d=3, n=1); X = met.remap(Yf); C = B.Curved(X, met, L)
        C0 = B.Curved(met.phi(X) % L, B.Metric('flat', L=L, d=3), L)
        out[str(e)] = dict(F={str(m): A.logdet(C.operator(m)) for m in MS}, Fflat={str(m): A.logdet(C0.operator(m)) for m in MS}, inc=C.incomplete, maxmap=float(np.abs((met.phi(X) - Yf + L / 2) % L - L / 2).max()))
    return dict(s=s, out=out, cpu_s=time.process_time() - t0)


if __name__ == '__main__':
    OUT.mkdir(parents=True, exist_ok=True)
    with Pool(4) as p:
        for r in p.imap_unordered(job, range(8)):
            (OUT / f"gaugez_{r['s']:03d}.json").write_text(json.dumps(r)); print(r['s'], '%.0f' % r['cpu_s'], flush=True)

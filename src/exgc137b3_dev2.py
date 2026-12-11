"""EX-GC137 3D development pilot 2 (dev seeds 137600000+): number-preserving metrics tt1 (det g = 1) and conf1
(volume-preserving conformal), same points for every eps (conf1 by a 1D remap), per-mass log-dets."""
import os, sys, json, time
from pathlib import Path
from multiprocessing import Pool
ROOT = Path(__file__).resolve().parents[1]; sys.path.insert(0, str(ROOT / 'src'))
import numpy as np, exgc137 as A, exgc137b as B
MS = (0.3, 0.6, 0.9, 1.2, 1.5); OUT = ROOT / 'results/EX-GC137/devB'


def job(j):
    L, s, eps, n, kinds = j; t0 = time.process_time(); d = 3
    rng = np.random.default_rng(137600000 + 1000 * int(L) + 10 * n + s); X = rng.random((rng.poisson(L ** d), d)) * L; out = {}
    for kind, e in [('flat', 0.0)] + [(k, x) for k in kinds for x in (eps, -eps)]:
        met = B.Metric(kind, eps=e, L=L, d=d, n=n); C = B.Curved(met.remap(X), met, L)
        out['0' if kind == 'flat' else f'{kind}_{e}'] = dict(n=len(X), F={str(m): A.logdet(C.operator(m)) for m in MS}, inc=C.incomplete, one=C.onesided, sumV=float(C.V.sum()))
    return dict(L=L, s=s, eps=eps, n=n, kinds=kinds, out=out, cpu_s=time.process_time() - t0)


if __name__ == '__main__':
    L = float(sys.argv[1]); eps = float(sys.argv[2]); n = int(sys.argv[3]); ns = int(sys.argv[4]); s0 = int(sys.argv[5]) if len(sys.argv) > 5 else 0
    kinds = sys.argv[6].split(',') if len(sys.argv) > 6 else ['tt1', 'conf1']
    with Pool(int(os.environ.get('MODELG_WORKERS', 3))) as p:
        for r in p.imap_unordered(job, [(L, s, eps, n, kinds) for s in range(s0, s0 + ns)]):
            (OUT / f"d3b_L{int(L)}_n{n}_e{eps}_{r['s']:03d}.json").write_text(json.dumps(r)); print(r['s'], '%.0f' % r['cpu_s'], flush=True)

"""EX-GC137 3D (2+1D) development pilot (dev seeds 137700000+): curved responses gauge/tt/conf on the random
substrate, gauge leftover vs flat construction on mapped points, per-mass log-dets."""
import os, sys, json, time
from pathlib import Path
from multiprocessing import Pool
ROOT = Path(__file__).resolve().parents[1]; sys.path.insert(0, str(ROOT / 'src'))
import numpy as np, exgc137 as A, exgc137b as B
MS = (0.3, 0.6, 0.9, 1.2, 1.5, 1.8); OUT = ROOT / 'results/EX-GC137/devB'


def job(j):
    L, s, eps, n, kinds = j; t0 = time.process_time(); d = 3
    rng = np.random.default_rng(137700000 + 1000 * int(L) + 10 * n + s)
    z = np.linspace(0, L, 2001); Xz = np.zeros((len(z), d)); Xz[:, 2] = z
    rmax = max(B.Metric(k, eps=e, L=L, d=d, n=n).sqrtg(Xz).max() for k in kinds for e in (eps, -eps)) * 1.000001
    N = rng.poisson(rmax * L ** d); X = rng.random((N, d)) * L; U = rng.random(N); out = {}
    for kind, e in [('flat', 0.0)] + [(k, x) for k in kinds for x in (eps, -eps)]:
        met = B.Metric(kind, eps=e, L=L, d=d, n=n); Y = X[U < met.sqrtg(X) / rmax]; C = B.Curved(Y, met, L)
        rec = dict(n=len(Y), F={str(m): A.logdet(C.operator(m)) for m in MS}, inc=C.incomplete, one=C.onesided, sumV=float(C.V.sum()))
        if kind == 'gauge':
            C0 = B.Curved(met.phi(Y) % L, B.Metric('flat', L=L, d=d), L); rec['Fflat'] = {str(m): A.logdet(C0.operator(m)) for m in MS}
        out['0' if kind == 'flat' else f'{kind}_{e}'] = rec
    return dict(L=L, s=s, eps=eps, n=n, kinds=kinds, out=out, cpu_s=time.process_time() - t0)


if __name__ == '__main__':
    L = float(sys.argv[1]); eps = float(sys.argv[2]); n = int(sys.argv[3]); ns = int(sys.argv[4]); s0 = int(sys.argv[5]) if len(sys.argv) > 5 else 0
    kinds = sys.argv[6].split(',') if len(sys.argv) > 6 else ['gauge', 'tt', 'conf']
    J = [(L, s, eps, n, kinds) for s in range(s0, s0 + ns)]
    with Pool(int(os.environ.get('MODELG_WORKERS', 3))) as p:
        for r in p.imap_unordered(job, J):
            (OUT / f"d3_L{int(L)}_n{n}_e{eps}_{r['s']:03d}.json").write_text(json.dumps(r)); print(r['s'], '%.0f' % r['cpu_s'], flush=True)

"""EX-GC137 development pilot (dev seeds 137900000+; not scored): cost, noise, PV choice, labelled-grid control."""
import os, sys, json, time
from pathlib import Path
from multiprocessing import Pool
ROOT = Path(__file__).resolve().parents[1]; sys.path.insert(0, str(ROOT / 'src'))
import numpy as np, exgc137 as G
MS = (0.0, 0.3, 0.6, 0.9, 1.2); EPS = (0.0, 0.15, -0.15, 0.3, -0.3); OUT = ROOT / 'results/EX-GC137/dev'


def job(j):
    kind, L, s = j; t0 = time.process_time(); F = {}
    if kind == 'tor':
        rng = np.random.default_rng(137900000 + 1000 * L + s); n = rng.poisson(L ** 4); u = rng.random((n, 4)); tris = None
    else:
        u = G.grid_u(L); tris = G.kuhn(L); n = len(u)
    for e in EPS:
        C = G.Complex4(u, G.strainB(L, e), tris=tris); F[str(e)] = {str(m): G.logdet(C.operator(m)) for m in MS}
    return dict(kind=kind, L=L, s=s, n=int(n), F=F, cpu_s=time.process_time() - t0)


if __name__ == '__main__':
    J = [('reg', 4, 0), ('reg', 5, 0)] + [('tor', L, s) for s in range(12) for L in (4, 5)]
    with Pool(3) as p:
        for r in p.imap_unordered(job, J):
            (OUT / f"{r['kind']}_{r['L']}_{r['s']:03d}.json").write_text(json.dumps(r)); print(r['kind'], r['L'], r['s'], '%.0f' % r['cpu_s'], flush=True)

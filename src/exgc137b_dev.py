"""EX-GC137 B1 development (dev seeds 137800000+): lattice curved responses (gauge/tt/conf), gauge construction
leftover vs flat Delaunay of the mapped points, per-sample noise.  Records per-mass log-dets."""
import os, sys, json, time
from pathlib import Path
from multiprocessing import Pool
ROOT = Path(__file__).resolve().parents[1]; sys.path.insert(0, str(ROOT / 'src'))
import numpy as np, exgc137 as A, exgc137b as B
MS = (0.0, 0.6, 0.9, 1.2); OUT = ROOT / 'results/EX-GC137/devB'


def coupled_points(L, s, eps_list, kinds):
    rng = np.random.default_rng(137800000 + 1000 * int(L) + s)
    z = np.linspace(0, L, 2001); Xz = np.zeros((len(z), 4)); Xz[:, 2] = z
    rmax = max(B.Metric(k, eps=e, L=L).sqrtg(Xz).max() for k in kinds for e in eps_list) * 1.000001
    n = rng.poisson(rmax * L ** 4); X = rng.random((n, 4)) * L; U = rng.random(n)
    return lambda met: X[U < met.sqrtg(X) / rmax]


def job(j):
    L, s, eps, kinds = j; t0 = time.process_time(); pts = coupled_points(L, s, [eps], kinds); out = {}
    F0 = None
    for kind in kinds:
        for e in (0.0, eps, -eps) if F0 is None else (eps, -eps):
            met = B.Metric(kind if e else 'flat', eps=e, L=L); X = pts(met); C = B.Curved(X, met, L)
            F = {str(m): A.logdet(C.operator(m)) for m in MS}
            rec = dict(n=len(X), F=F, inc=C.incomplete, one=C.onesided, zero=C.zero_star, sumV=float(C.V.sum()))
            if kind == 'gauge' and e:
                C0 = A.Complex4((met.phi(X) % L) / L, L * np.eye(4)); rec['Fflat'] = {str(m): A.logdet(C0.operator(m)) for m in MS}
            if e == 0.0: F0 = rec; out['0'] = rec
            else: out[f'{kind}_{e}'] = rec
    return dict(L=L, s=s, eps=eps, kinds=kinds, out=out, cpu_s=time.process_time() - t0)


if __name__ == '__main__':
    L = float(sys.argv[1]); eps = float(sys.argv[2]); ns = int(sys.argv[3]); s0 = int(sys.argv[4]) if len(sys.argv) > 4 else 0
    kinds = sys.argv[5].split(',') if len(sys.argv) > 5 else ['gauge', 'tt', 'conf']
    J = [(L, s, eps, kinds) for s in range(s0, s0 + ns)]
    with Pool(int(os.environ.get('MODELG_WORKERS', 4))) as p:
        for r in p.imap_unordered(job, J):
            (OUT / f"L{int(L)}_e{eps}_{r['s']:03d}.json").write_text(json.dumps(r)); print(r['s'], '%.0f' % r['cpu_s'], flush=True)

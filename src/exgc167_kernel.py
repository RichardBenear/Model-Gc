"""EX-GC167 step 3: exact lattice kernel Pi(q; theta0) for the n = 16 ring (GC166 model, set B, t = 0.5).
Gauss-Legendre q nodes on [0, 1.2]: 31 points at theta0 = pi, pi/2, pi/4; 21 points at pi (gate G4).
-> results/EX-GC167/exgc167_kernel.json. Our construction."""
import os
for k in ('OPENBLAS_NUM_THREADS', 'MKL_NUM_THREADS', 'OMP_NUM_THREADS'):
    os.environ[k] = '1'
import json, sys, time, platform
from pathlib import Path
import numpy as np
sys.path.insert(0, str(Path(__file__).resolve().parent))
import exgc165 as E5
import exgc166 as X

ROOT = Path(__file__).resolve().parents[1]
OUT = ROOT / 'results/EX-GC167/exgc167_kernel.json'
QMAX = 1.2


def qnodes(k):
    x, w = np.polynomial.legendre.leggauss(k)
    return QMAX * (x + 1) / 2, QMAX * w / 2


def main():
    t0 = time.process_time()
    G = E5.Grid(128, 32)
    out = dict(platform=platform.platform(), python=platform.python_version(), numpy=np.__version__, n=16,
               qmax=QMAX, runs=[])
    for th0, k in ((np.pi, 31), (np.pi / 2, 31), (np.pi / 4, 31), (np.pi, 21)):
        q, wq = qnodes(k)
        p0 = X.Pi_tot(G, 16, th0, 0.0)
        Pi = [X.Pi_tot(G, 16, th0, float(qq)) for qq in q]
        out['runs'].append(dict(theta0=th0, k=k, q=q.tolist(), wq=wq.tolist(), Pi0=p0, Pi=Pi))
        print(round(th0 / np.pi, 3), k, p0, time.process_time() - t0, flush=True)
    out['cpu_s'] = time.process_time() - t0
    OUT.write_text(json.dumps(out, indent=1))


if __name__ == '__main__':
    main()

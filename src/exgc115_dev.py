"""EX-GC115 development (grid convergence of the shifted contour). C, mu = 0.1, omega = 1.3 mu; L = 12, 16, 20.
Output results/EX-GC115/dev/conv.json. CVM, our construction."""
import os
for k in ('OMP_NUM_THREADS', 'OPENBLAS_NUM_THREADS', 'MKL_NUM_THREADS'):
    os.environ[k] = '1'
import json, sys, time
from multiprocessing import Pool
from pathlib import Path
import numpy as np
sys.path.insert(0, str(Path(__file__).resolve().parent))
import exgc115 as C
from exgc113 import SPEC
MU = 0.1; W = 1.3 * MU


def job(a):
    m, L, Q = a; t0 = time.process_time(); v = C.respC(m, L, [0, 0, 0, Q]); return dict(m=m, L=L, Q=str(Q), Pi=[v.real, v.imag], cpu_s=time.process_time() - t0)


if __name__ == '__main__':
    J = [(f * MU, L, Q) for L in (12, 16, 20) for f, _ in SPEC['C'] for Q in ((0, 1j * W) if L < 20 else (1j * W,))]
    with Pool(4) as p: R = p.map(job, J, chunksize=1)
    (C.OUT / 'dev' / 'conv.json').write_text(json.dumps(R, indent=1) + '\n'); print('cpu_h', sum(r['cpu_s'] for r in R) / 3600)

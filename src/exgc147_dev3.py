"""EX-GC147 development: iterative-solve cost on the flat 4D random spinor operator (exgc137 Complex4), mass 0.3,
BiCGStab with gamma5-free plain operator vs sparse LU.  CVM, our construction.  Usage: python src/exgc147_dev3.py L"""
import os
for _k in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS"): os.environ[_k] = "1"
import sys, time, json
from pathlib import Path
ROOT = Path(__file__).resolve().parents[1]; sys.path.insert(0, str(ROOT / 'src'))
import numpy as np, scipy.sparse.linalg as sl
import exgc137 as A
L = int(sys.argv[1]); rng = np.random.default_rng(147710000 + L); u = rng.random((rng.poisson(L ** 4), 4))
t0 = time.process_time(); C = A.Complex4(u, L * np.eye(4)); tb = time.process_time() - t0; out = dict(L=L, N=C.N, E=len(C.l), build_s=tb)
for m in (0.3, 1.2):
    K = C.operator(m).tocsr(); b = rng.normal(size=K.shape[0]) + 0j; it = [0]
    def cb(x): it[0] += 1
    t0 = time.process_time(); x, info = sl.bicgstab(K, b, rtol=1e-8, callback=cb); ts = time.process_time() - t0
    t0 = time.process_time(); y = K @ b; tmv = time.process_time() - t0
    out[str(m)] = dict(bicgstab_s=ts, iters=it[0], info=int(info), resid=float(np.linalg.norm(K @ x - b) / np.linalg.norm(b)), matvec_s=tmv)
    if L <= 6:
        t0 = time.process_time(); lu = sl.splu(K.tocsc(), permc_spec='COLAMD'); out[str(m)]['lu_s'] = time.process_time() - t0
    print(out, flush=True)
(ROOT / 'results/EX-GC147/dev' / f'dev3_L{L}.json').write_text(json.dumps(out, indent=1) + '\n')

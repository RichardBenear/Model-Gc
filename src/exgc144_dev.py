"""EX-GC144 development (throw-away seeds, not production): fixed-count ("number = volume") random samples,
W(eps=0) of the PV-balanced Hodge Dirac-Kahler vacuum at mass scales s.  CVM, our construction.
  python src/exgc144_dev.py d L nsamp scales...
"""
import os
for k in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS"): os.environ[k] = "1"
import json, sys, time
from concurrent.futures import ProcessPoolExecutor
import numpy as np
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import exgc133e as G
MS = np.array([1.0, 1.3, 1.6, 1.9]); ENT = 20261212   # dev entropy (production uses another)
OUT = os.path.join(os.path.dirname(os.path.dirname(os.path.abspath(__file__))), "results", "EX-GC144", "dev")

def job(a):
    d, L, k, scales = a; t = time.process_time()
    rng = np.random.default_rng(np.random.SeedSequence(ENT, spawn_key=(9, d, L, k)))
    U = rng.random((L ** d, d)); B = L * np.eye(d)
    cx = G.complex_for("P", U, L, B); Ms, vol = G.whitney(cx, B)
    masses = sorted({float(s * m) for s in scales for m in MS}); W = G.W_fast(cx, Ms, masses)
    return dict(d=d, L=L, k=k, N=len(U), n=cx.n, W={f"{m:.4f}": float(W[m]) for m in masses},
                minvol=float(vol.min()), cpu_s=time.process_time() - t)

if __name__ == "__main__":
    d, L, ns = int(sys.argv[1]), int(sys.argv[2]), int(sys.argv[3]); sc = [float(x) for x in sys.argv[4:]] or [1.0]
    os.makedirs(OUT, exist_ok=True)
    with ProcessPoolExecutor(int(os.environ.get("MODELG_WORKERS", 4))) as ex:
        for r in ex.map(job, [(d, L, k, sc) for k in range(ns)]):
            json.dump(r, open(os.path.join(OUT, f"d{d}_L{L}_k{r['k']:03d}.json"), "w")); print(r["k"], "%.1f s" % r["cpu_s"], flush=True)

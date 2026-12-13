"""EX-GC145 development (throw-away seeds): does the per-event vacuum noise track the uncancelled vacuum energy?
Same fixed-count substrate and engine as EX-GC144; adds a fifth PV mass so that STr m^4 ln m^2 = 0 (one-loop
continuum vacuum energy cancelled) and compares with the EX-GC144 spectrum on the same samples.  CVM, our construction.
  python src/exgc145_dev.py d L nsamp"""
import os
for k in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS"): os.environ[k] = "1"
import json, sys, time
from concurrent.futures import ProcessPoolExecutor
import numpy as np
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import exgc133e as G
MS = [1.0, 1.3, 1.6, 1.9, 2.2]; ENT = 20261214
OUT = os.path.join(os.path.dirname(os.path.dirname(os.path.abspath(__file__))), "results", "EX-GC145", "dev")

def job(a):
    d, L, k = a; t = time.process_time()
    rng = np.random.default_rng(np.random.SeedSequence(ENT, spawn_key=(145, d, L, k)))
    U = rng.random((L ** d, d)); B = L * np.eye(d); cx = G.complex_for("P", U, L, B); Ms, vol = G.whitney(cx, B)
    W = G.W_fast(cx, Ms, MS)
    return dict(d=d, L=L, k=k, N=len(U), n=cx.n, W={f"{m:.4f}": float(W[m]) for m in MS}, cpu_s=time.process_time() - t)

if __name__ == "__main__":
    d, L, ns = map(int, sys.argv[1:4]); os.makedirs(OUT, exist_ok=True)
    with ProcessPoolExecutor(4) as ex:
        for r in ex.map(job, [(d, L, k) for k in range(ns)]):
            json.dump(r, open(os.path.join(OUT, f"d{d}_L{L}_k{r['k']:03d}.json"), "w"))
    print("done", d, L)

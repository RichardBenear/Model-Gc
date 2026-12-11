"""EX-GC136 development (not scored): per-sample spread of the PV-balanced vacuum functional at zero strain, and of
its change under a small strain eps = 0.05 (below every scored strain), random substrate L 24."""
import os
for _k in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS"): os.environ[_k] = "1"
import sys, json, time; from pathlib import Path
ROOT = Path(__file__).resolve().parents[1]; sys.path.insert(0, str(ROOT / 'src'))
import numpy as np, exgc136 as G
PV = [(0.0, 1.0), (0.6, -1.8), (0.9, 0.8)]
def F(T): return {m: T.logdet(m) for m, _ in PV}
out = []; t0 = time.process_time()
for s in range(8):
    rng = np.random.default_rng(1000 + s); L = 24; n = rng.poisson(L * L); u = rng.random((n, 2))
    a = F(G.Torus(u, L * np.eye(2))); b = F(G.Torus(u, L * np.diag([np.exp(0.05), np.exp(-0.05)])))
    out.append(dict(F0={str(k): v for k, v in a.items()}, dF={str(k): b[k] - a[k] for k in a}, dFbal=sum(c * (b[m] - a[m]) for m, c in PV), Fbal=sum(c * a[m] for m, c in PV)))
db = np.array([o['dFbal'] for o in out]); d0 = np.array([o['dF']['0.0'] for o in out])
res = dict(samples=out, sd_dF_phys=float(d0.std(ddof=1)), sd_dF_bal=float(db.std(ddof=1)), mean_dF_bal_eps005=float(db.mean()), cpu_s=time.process_time() - t0)
json.dump(res, open(ROOT / 'results/EX-GC136/dev/dev_noise.json', 'w'), indent=1); print({k: v for k, v in res.items() if k != 'samples'})

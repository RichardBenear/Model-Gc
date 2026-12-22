"""EX-GC167 step 7: Z(theta) and V(theta) tables for the n = 24 ring, set B, t = 0.5 (GC166 Stage A code path).
-> results/EX-GC167/exgc167_tables24.json. Our construction."""
import os
for k in ('OPENBLAS_NUM_THREADS', 'MKL_NUM_THREADS', 'OMP_NUM_THREADS'):
    os.environ[k] = '1'
import json, sys, time
from pathlib import Path
import numpy as np
sys.path.insert(0, str(Path(__file__).resolve().parent))
import exgc165 as E5
import exgc166 as X
from exgc166_stage import THZ, meta

ROOT = Path(__file__).resolve().parents[1]
t0 = time.process_time()
G = E5.Grid(128, 32)
out = meta(); out['Z'] = []
for th in THZ:
    p0, z, Z = X.Z_of(G, 24, th)
    out['Z'].append(dict(n=24, theta=float(th), Pi0=p0, zq=z, Z=Z))
    print('Z', round(th / np.pi, 5), p0, Z, flush=True)
thV = np.linspace(0, np.pi, 257)
out['thetaV'] = thV.tolist()
out['V'] = {'24': X.V_curve(24, thV, E5.grid4()).tolist()}
out['cpu_s'] = time.process_time() - t0
(ROOT / 'results/EX-GC167/exgc167_tables24.json').write_text(json.dumps(out, indent=1))

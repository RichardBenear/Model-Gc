"""EX-GC183 recompute through different routes (kernel substrate, m 0.5):
(1) couplings from a periodic cKDTree neighbour list (sparse, explicit loop over pairs) instead of dense min-image arrays;
(2) E0 from the generalised eigenproblem (K + m^2 M, M) instead of W;
(3) stiffness sample s0, cross polarisation, eps 0.01, n = 1, 2 and uniform; entropy R 8 sample 0 by the symplectic
    route of src/exgc181_recompute.py.
python src/exgc183_recompute.py -> results/EX-GC183/EX-GC183_recompute.json"""
import os
for k in ('OMP_NUM_THREADS', 'OPENBLAS_NUM_THREADS', 'MKL_NUM_THREADS'): os.environ[k] = '1'
import json, importlib.util
from pathlib import Path
import numpy as np
from scipy.linalg import eigh
from scipy.spatial import cKDTree
def _load(n, p):
    sp = importlib.util.spec_from_file_location(n, p); m = importlib.util.module_from_spec(sp); sp.loader.exec_module(m); return m
G = _load('g183', 'src/exgc183.py'); R181 = _load('r181', 'src/exgc181_recompute.py') if False else None
rec = json.loads(Path('results/EX-GC183/EX-GC183_kernel_m0.5.json').read_text()); m = 0.5; L = 16; S, C = G.SIG, G.CUT

def KM_tree(x, box, eps, f, k):
    t = cKDTree(x % box if box else x, boxsize=box); pairs = t.query_pairs(C * S * 1.05, output_type='ndarray'); n = len(x)
    ph_site = np.ones(n) if f == 'uni' else (np.cos if f == 'cos' else np.sin)(k * x[:, 2]); mu = np.sqrt(1 - (eps * ph_site) ** 2)
    K = np.zeros((n, n))
    for i, j in pairs:
        d = x[j] - x[i]
        if box: d -= box * np.round(d / box)
        zm = x[i, 2] + d[2] / 2; ph = 1.0 if f == 'uni' else (np.cos if f == 'cos' else np.sin)(k * zm)
        q = d @ d + 2 * eps * ph * d[0] * d[1]
        if q > (C * S) ** 2: continue
        c = mu[i] * mu[j] * np.exp(-q / (4 * S * S)) / (4 * np.pi * S * S) ** 1.5 / (2 * S * S)
        K[i, j] -= 2 * c; K[j, i] -= 2 * c; K[i, i] += 2 * c; K[j, j] += 2 * c
    return K, mu
def E0(x, eps, f, k):
    K, M = KM_tree(x, L, eps, f, k); w = eigh(K + m * m * np.diag(M), np.diag(M), eigvals_only=True); return 0.5 * np.sqrt(np.clip(w, 0, None)).sum()
r = rec['B']['s0']; x, _, _ = G.G182.periodic_random(L, r['seed']); e0 = E0(x, 0, 'uni', 0); eps = 0.01
E2 = lambda f, k: (E0(x, eps, f, k) + E0(x, -eps, f, k) - 2 * e0) / 2; u = E2('uni', 0)
out = dict(E0=dict(recompute=e0, record=r['E0']), uni=dict(recompute=u / eps ** 2, record=r['cross']['0.01']['uni']))
for nn in ('1', '2'):
    k = 2 * np.pi * int(nn) / L; out[f'P{nn}'] = dict(recompute=(E2('cos', k) + E2('sin', k) - u) / eps ** 2, record=r['cross']['0.01'][nn]['P'])
src = Path('src/exgc181_recompute.py').read_text(); ns = {}; exec(src.split("m = rec['plan']['m']")[0].replace("rec = json.loads(Path('results/EX-GC181/EX-GC181_results.json').read_text())", ''), ns)
e = rec['ent']['R8_s0']; xb = G.G181.random_ball(8, e['seed']); K, M = KM_tree(xb, None, 0, 'uni', 0)
out['ent_R8_s0'] = {o: dict(recompute=ns['ent2'](xb, K, M, m, G.G181.NORMALS[o]), record=e['S'][o]) for o in ('100', '111')}
for v in list(out.values()):
    if 'record' in v: v['rel'] = v['recompute'] / v['record'] - 1
    else:
        for w in v.values(): w['rel'] = w['recompute'] / w['record'] - 1
Path('results/EX-GC183/EX-GC183_recompute.json').write_text(json.dumps(out, indent=1) + '\n'); print(json.dumps(out, indent=1))

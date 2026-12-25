"""EX-GC187 recompute (separate path): spectrum from singular values of the real antisymmetric (C - C^T)/2 (scipy
svdvals; eigenvalues of i Delta are +- these) instead of complex eigvalsh; interval counts by explicit loops over
related pairs instead of the C@C matrix trick. Shared: the order generator in src/exgc187.py (same seeds).
python src/exgc187_recompute.py -> results/EX-GC187/EX-GC187_recompute.json"""
import json, importlib.util
import numpy as np
from scipy.linalg import svdvals
sp = importlib.util.spec_from_file_location('g187', 'src/exgc187.py'); g = importlib.util.module_from_spec(sp); sp.loader.exec_module(g)
res = json.load(open('results/EX-GC187/EX-GC187_results.json'))['runs']; out = {}
for N in (64, 256):
    for kind in ('sprinkle', 'layer2', 'KR'):
        for s in (0, 1):
            rng = np.random.default_rng([g.PLAN['seed'], N, g.PLAN['kinds'].index(kind), s]); C = g.order(kind, N, rng)
            sv = svdvals((C - C.T) / 2); sv = np.sort(sv)[::-1][::2]           # each value appears twice (pairs +-)
            lp = sv[sv > 1e-9 * sv.max()]
            succ = [set(np.nonzero(C[i])[0]) for i in range(N)]; pred = [set(np.nonzero(C[:, j])[0]) for j in range(N)]
            cnt = [0, 0, 0]
            for i in range(N):
                for j in succ[i]:
                    k = len(succ[i] & pred[j])
                    if k < 3: cnt[k] += 1
            S = 2 * (N - 2 * cnt[0] + 4 * cnt[1] - 2 * cnt[2]); e = res[f'{kind}_N{N}_s{s}']
            out[f'{kind}_N{N}_s{s}'] = dict(trW_rel=float(lp.sum() / e['trW'] - 1), Gamma_abs=float(-np.log(lp).sum() - e['Gamma']), S_BD=S, S_BD_engine=e['S_BD'])
json.dump(out, open('results/EX-GC187/EX-GC187_recompute.json', 'w'), indent=1)
print(max(abs(v['trW_rel']) for v in out.values()), max(abs(v['Gamma_abs']) for v in out.values()), all(v['S_BD'] == v['S_BD_engine'] for v in out.values()))

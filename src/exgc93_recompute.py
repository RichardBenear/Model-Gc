"""EX-GC93 separate recomputation path (no exgc93/exgc93_sea code): rebuild the full L^3 x L^3 stiffness matrix
from the archived response column, solve the mean-constrained linear system for each source's field by a dense
solve, contract with the translated probe charge; rebuild E_N and F from the raw Delta records.
Shared dependencies: archived column, charges and Delta values (not a second simulation)."""
import json, math, pathlib, numpy as np
R = pathlib.Path(__file__).resolve().parent.parent / 'results' / 'EX-GC93'
cal = json.loads((R / 'EX-GC93_calibration.json').read_text()); res = json.loads((R / 'EX-GC93_results.json').read_text())
out = {}
for L, dl in ((10, 0.1), (8, 0.1), (8, 0.05)):
    a = np.array(cal['boxes'][str(L)]['a']).reshape(L, L, L); V = L ** 3
    idx = np.array(np.unravel_index(np.arange(V), (L, L, L))).T
    diff = (idx[:, None, :] - idx[None, :, :]) % L
    A = a[diff[..., 0], diff[..., 1], diff[..., 2]]                      # A[x, y] = a(x - y)
    # bordered system: minimise 1/2 n.A n + q.n subject to sum n = 0
    M = np.zeros((V + 1, V + 1)); M[:V, :V] = A; M[:V, V] = 1; M[V, :V] = 1
    q = np.array(cal['boxes'][str(L)]['sets'][str(dl)]['q']).reshape(L, L, L)
    sol = np.linalg.solve(M, np.concatenate([-q.ravel(), [0.0]]))[:V].reshape(L, L, L)   # field of the source at origin
    run = lambda t: res['runs'][f'{L}:{dl}:{t}']['Delta']; Ds = run('single')
    keys = [k for k in cal['boxes'][str(L)]['sets'][str(dl)]['E_pred']]
    cfg = {k: v for k, v in res['runs'].items() if v['L'] == L and v['delta'] == dl and v['tag'] in keys}
    Ep = {}; EN = {}
    for k in keys:
        r = cfg[f'{L}:{dl}:{k}']['r']; Ep[k] = float(np.sum(np.roll(q, r, axis=(0, 1, 2)) * sol)); EN[k] = run(k) - 2 * Ds
    agree = max(abs(Ep[k] / cal['boxes'][str(L)]['sets'][str(dl)]['E_pred'][k] - 1) for k in keys)
    sc = [k for k in keys if k not in ('ax1', 'fa1', 'bo1', 'exch', 'rot')]
    fp = [('ax2', 'ax3'), ('ax3', 'ax4')] + ([('ax4', 'ax5')] if L == 10 else []) + [('fa1', 'fa2'), ('fa2', 'fa3'), ('bo1', 'bo2')]
    eE = max(abs(EN[k] / Ep[k] - 1) for k in sc); eF = max(abs((EN[b] - EN[a_]) / (Ep[b] - Ep[a_]) - 1) for a_, b in fp)
    signs = {f'{a_}>{b}': ('attract' if EN[b] - EN[a_] > 0 else 'repel') for a_, b in fp}
    out[f'{L}:{dl}'] = dict(pred_agreement=agree, maxrelE=eE, maxrelF=eF, signs=signs)
    print(L, dl, f'pred agree {agree:.1e}  E {eE:.3%}  F {eF:.3%}', signs)
(R / 'EX-GC93_recompute.json').write_text(json.dumps(out, indent=1) + '\n')

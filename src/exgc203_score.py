"""EX-GC203 scorer (rules frozen in the LOG row).  F = ln weight; kappa = 1/(16 pi G) > 0 = attraction.  Shear: (cos + sin - uniform)/(-k^2 V), long wave from n = 1, 2.
Size: (cos + sin - squeeze'' - 4 squeeze')/(12 k^2 V), long wave from a straight line in k^2 through n = 1, 2, 3 with fixed error weights .096 : .017 : .015 (from the
cell-volume test on three EX-GC202 networks).  The fermion rows use the EX-GC202 records for the ripples.  Errors: leave one network out."""
import json
import numpy as np
from pathlib import Path
from scipy.stats import t as tdist
R = Path(__file__).resolve().parents[1] / 'results'; r = [json.loads(p.read_text()) for p in sorted((R / 'EX-GC203/records').glob('s*.json'))]; r = [q for q in r if not q['incomplete']]; old = [json.loads((R / f"EX-GC202/records/s{q['s']:02d}.json").read_text()) for q in r]
n = len(r); V = 3456.; k2 = (2 * np.pi * np.arange(1, 4) / 16) ** 2; tq = tdist.ppf(.975, n - 1); X = np.stack([np.ones(3), k2], 1); W = np.diag(np.array([.096, .017, .015]) ** -2.); LINE = (np.linalg.inv(X.T @ W @ X) @ X.T @ W)[0]
def loo(f, x): v = np.array([f(np.delete(x, i, 0)) for i in range(n)]); return [float(f(x)), float(np.sqrt((n - 1) / n * ((v - v.mean(0)) ** 2).sum()))]
def table(g1, g2, cells2=False):
    """g(j, channel) -> first / second derivative of F in network j"""
    sh = np.array([[(g2(j, f'tt1_cos{i}') + g2(j, f'tt1_sin{i}') - g2(j, 'tt1_uni')) / (-k2[i - 1] * V) for i in (1, 2)] for j in range(n)]); sq = np.array([g2(j, 'squeeze') + 4 * g1(j, 'squeeze') for j in range(n)])
    raw = np.array([[(g2(j, f'conf1_cos{i}') + g2(j, f'conf1_sin{i}')) / (12 * k2[i - 1] * V) for i in (1, 2, 3)] for j in range(n)]); sz = raw - sq[:, None] / (12 * k2 * V); a = np.concatenate([sh, sz], 1)
    S0 = lambda y: (y[:, :2] @ [4 / 3, -1 / 3]).mean(); C0 = lambda y: (y[:, 2:] @ LINE).mean(); Q = loo(lambda y: C0(y) / S0(y), a); h = tq * Q[1]; inside = abs(Q[0] - 1) <= h; m = lambda y: y.mean()
    return dict(shear_n=[loo(m, sh[:, i]) for i in range(2)], size_n=[loo(m, sz[:, i]) for i in range(3)], size_n_uncorrected=[loo(m, raw[:, i]) for i in range(3)], shear=loo(S0, a), size=loo(C0, a), ratio=Q, half_width=h,
                one_G='FAIL' if not inside else 'PASS' if h <= .25 else 'UNRESOLVED', uniform_shear=loo(m, np.array([g2(j, 'tt1_uni') for j in range(n)])), uniform_squeeze=loo(m, sq))
res = {}
for i, m in enumerate(r[0]['masses']): res[f'scalar m={m}'] = table(lambda j, c: r[j]['d1'][c][i], lambda j, c: r[j]['d2'][c][i])
res['cells (sum ln V)'] = table(lambda j, c: r[j]['d1'][c][-1], lambda j, c: r[j]['d2'][c][-1])
fe = lambda j, c: old[j]['ch'][c]['d2_lndetK'][0] - old[j]['ch'][c]['d2_4lnV'] if c != 'squeeze' else r[j]['fermion']['d2_lndetK'] - r[j]['fermion']['d2_4lnV']; res['fermion m=0.6 r=1'] = table(lambda j, c: r[j]['fermion']['d1_lndetK'] - r[j]['fermion']['d1_4lnV'], fe)
if __name__ == '__main__':
    (R / 'EX-GC203/EX-GC203_score.json').write_text(json.dumps(dict(networks=n, cpu_core_h=sum(q['cpu_s'] for q in r) / 3600, **res), indent=1)); f = lambda p: '%.5f(%.5f)' % tuple(p); print('networks', n, 'core-h', sum(q['cpu_s'] for q in r) / 3600, 'line weights', LINE)
    for k, v in res.items(): print(k, '\n  shear', *map(f, v['shear_n']), '->', f(v['shear']), '\n  size', *map(f, v['size_n']), '->', f(v['size']), '(uncorrected', *map(f, v['size_n_uncorrected']), ')\n  ratio', f(v['ratio']), 'half', round(v['half_width'], 3), v['one_G'], 'uni', f(v['uniform_shear']), f(v['uniform_squeeze']))

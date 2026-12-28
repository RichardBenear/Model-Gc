"""EX-GC228 scorer: the EX-GC203 rules unchanged (exgc203_score.table), applied to the corrected fermion (metric curvature), plain Wilson, scalar; Regge reported unscored."""
import json, numpy as np
from pathlib import Path
from scipy.stats import t as tdist
R = Path(__file__).resolve().parents[1] / 'results/EX-GC228'
r = [json.loads(p.read_text()) for p in sorted((R / 'records').glob('s*.json'))]; inc = [q['s'] for q in r if q['incomplete']]; r = [q for q in r if not q['incomplete']]
n = len(r); V = float(np.prod(r[0]['box'])); k2 = (2 * np.pi * np.arange(1, 4) / r[0]['box'][2]) ** 2; tq = tdist.ppf(.975, n - 1)
X = np.stack([np.ones(3), k2], 1); W = np.diag(np.array([.096, .017, .015]) ** -2.); LINE = (np.linalg.inv(X.T @ W @ X) @ X.T @ W)[0]
def loo(f, x): v = np.array([f(np.delete(x, i, 0)) for i in range(n)]); return [float(f(x)), float(np.sqrt((n - 1) / n * ((v - v.mean(0)) ** 2).sum()))]
def table(key):
    g1 = lambda j, c: r[j]['d1'][c][key]; g2 = lambda j, c: r[j]['d2'][c][key]
    sh = np.array([[(g2(j, f'tt1_cos{i}') + g2(j, f'tt1_sin{i}') - g2(j, 'tt1_uni')) / (-k2[i - 1] * V) for i in (1, 2)] for j in range(n)]); sq = np.array([g2(j, 'squeeze') + 4 * g1(j, 'squeeze') for j in range(n)])
    raw = np.array([[(g2(j, f'conf1_cos{i}') + g2(j, f'conf1_sin{i}')) / (12 * k2[i - 1] * V) for i in (1, 2, 3)] for j in range(n)]); sz = raw - sq[:, None] / (12 * k2 * V); a = np.concatenate([sh, sz], 1)
    S0 = lambda y: (y[:, :2] @ [4 / 3, -1 / 3]).mean(); C0 = lambda y: (y[:, 2:] @ LINE).mean(); Q = loo(lambda y: C0(y) / S0(y), a); h = tq * Q[1]; inside = abs(Q[0] - 1) <= h; m = lambda y: y.mean()
    return dict(shear_n=[loo(m, sh[:, i]) for i in range(2)], size_n=[loo(m, sz[:, i]) for i in range(3)], shear=loo(S0, a), size=loo(C0, a), ratio=Q, half_width=float(h),
                one_G='FAIL' if not inside else 'PASS' if h <= .25 else 'UNRESOLVED')
res = {k: table(k) for k in ('metric', 'wilson', 'scalar')}
try: res['regge (unscored)'] = table('regge')
except Exception as e: res['regge (unscored)'] = str(e)
c = res['metric']; fc = dict(E1=bool(.07 <= c['shear'][0] <= .15), E2=bool(c['size'][0] > 2 * c['size'][1]), E3=c['one_G'] == 'PASS')
out = dict(networks=n, incomplete_dropped=inc, cpu_core_h=sum(q['cpu_s'] for q in r) / 3600, line_weights=LINE.tolist(), **res, forecasts=fc)
if __name__ == '__main__':
    (R / 'EX-GC228_score.json').write_text(json.dumps(out, indent=1) + '\n'); f = lambda p: '%.5f(%.5f)' % tuple(p)
    print('networks', n, 'dropped', inc, 'core-h %.3f' % out['cpu_core_h'])
    for k, v in res.items():
        if isinstance(v, str): print(k, v); continue
        print(k, '\n  shear', *map(f, v['shear_n']), '->', f(v['shear']), '\n  size', *map(f, v['size_n']), '->', f(v['size']), '\n  ratio', f(v['ratio']), 'half %.3f' % v['half_width'], v['one_G'])
    print(fc)

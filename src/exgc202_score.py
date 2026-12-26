"""EX-GC202 scorer (rules frozen in the LOG row).  kappa = 1/(16 pi G) in spacing^-2, positive = attraction.  Per network: shear ripple (cos + sin - uniform)/(-k^2 V),
size ripple (cos + sin)/(12 k^2 V); long-wave value from n = 1, 2, 3 by the parabola in k^2 through the three points.  Errors: leave one network out."""
import json
import numpy as np
from scipy.stats import t as tdist
from exgc202 import Path
OUT = Path(__file__).resolve().parents[1] / 'results/EX-GC202'; W3 = np.array([1.5, -.6, .1]); W2 = np.array([4 / 3, -1 / 3, 0.])
def loo(f, x): n = len(x); v = np.array([f(np.delete(x, i, 0)) for i in range(n)]); return float(f(x)), float(np.sqrt((n - 1) / n * ((v - v.mean(0)) ** 2).sum()))
def main():
    R = [json.loads(p.read_text()) for p in sorted((OUT / 'records').glob('s*.json'))]; R = [r for r in R if not r['incomplete']]; n = len(R); V = np.prod(R[0]['L']); k2 = (2 * np.pi * np.arange(1, 4) / R[0]['L'][2]) ** 2; q = tdist.ppf(.975, n - 1); res = dict(networks=n)
    for j, (m, r) in enumerate(R[0]['combos']):
        for op in ('D+m', 'K', 'cells'):
            val = lambda c: c['d2_lndetK'][j] - c['d2_4lnV'] if op == 'D+m' else (c['d2_lndetK'][j] if op == 'K' else -c['d2_4lnV'])
            x = np.array([[[(val(o['ch'][f'tt1_cos{i}']) + val(o['ch'][f'tt1_sin{i}']) - val(o['ch']['tt1_uni'])) / (-k2[i - 1] * V) for i in (1, 2, 3)],
                           [(val(o['ch'][f'conf1_cos{i}']) + val(o['ch'][f'conf1_sin{i}'])) / (12 * k2[i - 1] * V) for i in (1, 2, 3)]] for o in R])
            row = dict(shear_by_n=[loo(lambda y: y[:, 0, i].mean(), x) for i in range(3)], size_by_n=[loo(lambda y: y[:, 1, i].mean(), x) for i in range(3)], uniform=loo(lambda y: y.mean(), np.array([val(o['ch']['tt1_uni']) for o in R])))
            for nm, w in (('3pt', W3), ('2pt', W2)):
                T, C = loo(lambda y: (y[:, 0] @ w).mean(), x), loo(lambda y: (y[:, 1] @ w).mean(), x); Q = loo(lambda y: (y[:, 1] @ w).mean() / (y[:, 0] @ w).mean(), x); row[nm] = dict(shear=T, size=C, ratio=Q)
            Q = row['3pt']['ratio']; half = float(np.hypot(q * Q[1], Q[0] - row['2pt']['ratio'][0])); inside = abs(Q[0] - 1) <= half
            row['one_G'] = dict(ratio=Q[0], half_width=half, verdict='FAIL' if not inside else ('PASS' if half <= .15 else 'UNRESOLVED')); res[f'r={r} {op}'] = row
    (OUT / 'EX-GC202_score.json').write_text(json.dumps(res, indent=1)); f = lambda p: '%.4f(%.4f)' % tuple(p)
    for k, v in res.items():
        if k != 'networks': print(k, '| shear', *map(f, v['shear_by_n']), '->', f(v['3pt']['shear']), '| size', *map(f, v['size_by_n']), '->', f(v['3pt']['size']), '| ratio', f(v['3pt']['ratio']), '2pt', f(v['2pt']['ratio']), v['one_G']['verdict'], '%.3f' % v['one_G']['half_width'], '| uni %.0f(%.0f)' % tuple(v['uniform']))
    return res
if __name__ == '__main__': main()

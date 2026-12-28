"""EX-GC229 scorer: EX-GC203 rules unchanged (same table as exgc228_score), on the new networks (metric, holonomy, wilson, scalar) and pooled with EX-GC228 (metric, wilson, scalar)."""
import json, numpy as np
from pathlib import Path
from scipy.stats import t as tdist
RES = Path(__file__).resolve().parents[1] / 'results'
X = None


def load(d): r = [json.loads(p.read_text()) for p in sorted((RES / d / 'records').glob('s*.json'))]; return [q for q in r if not q['incomplete']], [q['s'] for q in r if q['incomplete']]


def table(r, key):
    n = len(r); V = float(np.prod(r[0]['box'])); k2 = (2 * np.pi * np.arange(1, 4) / r[0]['box'][2]) ** 2; tq = tdist.ppf(.975, n - 1)
    Xm = np.stack([np.ones(3), k2], 1); W = np.diag(np.array([.096, .017, .015]) ** -2.); LINE = (np.linalg.inv(Xm.T @ W @ Xm) @ Xm.T @ W)[0]
    def loo(f, x): v = np.array([f(np.delete(x, i, 0)) for i in range(n)]); return [float(f(x)), float(np.sqrt((n - 1) / n * ((v - v.mean(0)) ** 2).sum()))]
    g1 = lambda j, c: r[j]['d1'][c][key]; g2 = lambda j, c: r[j]['d2'][c][key]
    sh = np.array([[(g2(j, f'tt1_cos{i}') + g2(j, f'tt1_sin{i}') - g2(j, 'tt1_uni')) / (-k2[i - 1] * V) for i in (1, 2)] for j in range(n)]); sq = np.array([g2(j, 'squeeze') + 4 * g1(j, 'squeeze') for j in range(n)])
    raw = np.array([[(g2(j, f'conf1_cos{i}') + g2(j, f'conf1_sin{i}')) / (12 * k2[i - 1] * V) for i in (1, 2, 3)] for j in range(n)]); sz = raw - sq[:, None] / (12 * k2 * V); a = np.concatenate([sh, sz], 1)
    S0 = lambda y: (y[:, :2] @ [4 / 3, -1 / 3]).mean(); C0 = lambda y: (y[:, 2:] @ LINE).mean(); Q = loo(lambda y: C0(y) / S0(y), a); h = tq * Q[1]; inside = abs(Q[0] - 1) <= h; m = lambda y: y.mean()
    return dict(n=n, shear_n=[loo(m, sh[:, i]) for i in range(2)], size_n=[loo(m, sz[:, i]) for i in range(3)], shear=loo(S0, a), size=loo(C0, a), ratio=Q, half_width=float(h),
                one_G='FAIL' if not inside else 'PASS' if h <= .25 else 'UNRESOLVED', _sh=sh)


r9, inc9 = load('EX-GC229'); r8, inc8 = load('EX-GC228')
res = {k: table(r9, k) for k in ('holonomy', 'metric', 'wilson', 'scalar')}; pool = {k: table(r8 + r9, k) for k in ('metric', 'wilson', 'scalar')}
hs = res['holonomy']['_sh'] @ [4 / 3, -1 / 3]; ms = res['metric']['_sh'] @ [4 / 3, -1 / 3]; rel = hs / ms
ratio_h_m = [float(hs.mean() / ms.mean()), float(np.std(rel, ddof=1) / np.sqrt(len(rel)))]
for d in list(res.values()) + list(pool.values()): d.pop('_sh')
fc = dict(H2=bool(res['holonomy']['shear'][0] > 2 * res['holonomy']['shear'][1]), H3=bool(abs(ratio_h_m[0] - 1) <= .35), H4=res['holonomy']['one_G'] != 'FAIL', P1=pool['metric']['one_G'] == 'PASS')
out = dict(new_networks=len(r9), dropped=dict(gc229=inc9, gc228=inc8), cpu_core_h=sum(q['cpu_s'] for q in r9) / 3600, new=res, pooled=pool, holonomy_over_metric_shear=ratio_h_m, forecasts=fc)
if __name__ == '__main__':
    (RES / 'EX-GC229/EX-GC229_score.json').write_text(json.dumps(out, indent=1) + '\n'); f = lambda p: '%.5f(%.5f)' % tuple(p)
    print('new networks', len(r9), 'dropped', out['dropped'], 'core-h %.3f' % out['cpu_core_h'])
    for lab, D in (('NEW', res), ('POOLED', pool)):
        for k, v in D.items(): print(lab, k, v['n'], '\n  shear', *map(f, v['shear_n']), '->', f(v['shear']), '\n  size', *map(f, v['size_n']), '->', f(v['size']), '\n  ratio', f(v['ratio']), 'half %.3f' % v['half_width'], v['one_G'])
    print('holonomy/metric shear', ratio_h_m, fc)

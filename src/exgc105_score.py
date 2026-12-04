"""EX-GC105 scoring (plan S1-S4) -> results/EX-GC105/EX-GC105_results.json. Our construction; not LaViolette's Model G."""
import json, sys
from pathlib import Path
import numpy as np
from scipy.optimize import brentq
ROOT = Path(__file__).resolve().parents[1]; OUT = ROOT / 'results/EX-GC105'; REC = OUT / 'records'
sys.path.insert(0, str(ROOT / 'src'))
from exgc105 import MS, QS, LPS, LB
R = [json.loads(p.read_text()) for p in REC.glob('*.json')]
S1r = {(r['m'], r['Lp'], r['dir'], r['tensor']): r for r in R if r['stage'] == 1}
S2r = {(r['rule'], r['m'], r['tensor'], r['j']): r for r in R if r['stage'] == 2}
CH = json.loads((OUT / 'checks.json').read_text()); FB = json.loads((OUT / 'flat_bands.json').read_text())
G104 = json.loads((ROOT / 'results/EX-GC104/EX-GC104_results.json').read_text())['partA']


def fitK(x2, y):
    A = np.stack([x2, x2 ** 2], 1); return float(np.linalg.lstsq(A, y, rcond=None)[0][0])


# Stage 1
st1 = {}
for (m, Lp, dn, tk), r in S1r.items():
    q2 = np.array(QS) ** 2; z = r['res']['0']
    st1[f'{m:g}_{Lp}_{dn}_{tk}'] = {k: fitK(q2, np.array([r['res'][f'{q:g}'][k] - z[k] for q in QS])) for k in ('Pi', 'contact', 'pair')} | dict(kappa0=z['kappa_t'])
# Stage 2
st2 = {}; ks = np.array([(2 * np.pi * j / LB) ** 2 for j in (1, 2, 3)])
for rule in ('F', 'W'):
    for m in MS:
        for i, tk in enumerate(('p', 'x')):
            rs = [S2r[(rule, m, tk, j)] for j in range(4)]; d = {k: fitK(ks, np.array([x[k] - rs[0][k] for x in rs[1:]])) for k in ('Pi', 'contact', 'pair')}
            Pren = rs[1]['Pi'] - rs[0]['Pi']; g = np.array(rs[1]['pole']['g']); Dl = np.array(rs[1]['pole']['Delta'])
            DRi = lambda y: Pren + 2 * (g * y * y / (Dl * (Dl ** 2 + y * y))).sum(); grow = None
            if DRi(1e-9) < 0 and DRi(1e3) > 0: grow = brentq(DRi, 1e-9, 1e3)
            elif DRi(1e-9) < 0: grow = 'no sign change up to 1e3'
            DR = lambda w: Pren - 2 * (g * w * w / (Dl * (Dl ** 2 - w * w))).sum(); gap = float(Dl.min()); real = None
            if Pren > 0 and DR(gap * (1 - 1e-9)) < 0:
                w0 = brentq(DR, 1e-9, gap * (1 - 1e-9)); h = 1e-6 * w0; real = dict(root=w0, Z=float(-1 / ((DR(w0 + h) - DR(w0 - h)) / (4 * h * w0))), gap=gap)
            st2[f'{rule}_{m:g}_{tk}'] = d | dict(kappa0=rs[0]['kappa_t'], Pi_ren_j1=Pren, growth=grow, real_pole=real, speed=(float(np.sqrt(d['Pi'] / rs[0]['kappa_t'])) if d['Pi'] > 0 else None),
                                                 fd_rel=max(abs(x['Pi'] / x['Pi_fd5'] - 1) for x in rs), min_M_eig=min(x['min_M_eig'] for x in rs))
# flat speeds: E/|p| = c (1 + a p^2), intercept from the three points
fl = {}
for rule, dd in FB.items():
    for dn, v in dd.items():
        p = np.array(v['p']); y = np.array(v['E']) / p; fl[f'{rule}_{dn}'] = float(np.polyfit(p ** 2, y, 1)[1])
# scores
S1 = dict(a=CH['S1a']['max_rel'], b=max(v['fd_rel'] for v in st2.values()), c=dict(W=CH['W'], F=CH['F'], W_curved=CH['W_curved_min_eig']),
          d=max(abs(st1[f'{m:g}_{LPS[1]}_{dn}_{tk}']['Pi'] / st1[f'{m:g}_{LPS[0]}_{dn}_{tk}']['Pi'] - 1) for m in MS for dn in ('100', '111') for tk in ('p', 'x')))
S1['pass'] = bool(S1['a'] <= 1e-7 and S1['b'] <= 1e-6 and CH['W']['flat_min_eig'] > 0 and CH['W']['flat_M_p0_minus_1'] <= 1e-12 and CH['W_curved_min_eig'] > 0 and S1['d'] <= 1e-3)
S2 = {m: dict(K_direct=st1[f'{m:g}_{LPS[1]}_100_x']['Pi'], K_GC104=G104[f'{m:g}_32_100']['K'][1][1]) for m in MS}
for v in S2.values(): v['rel'] = v['K_direct'] / v['K_GC104'] - 1
S2['pass'] = bool(all(S2[m]['K_direct'] < 0 and abs(S2[m]['rel']) <= 0.05 for m in MS))
S3 = {m: {tk: dict(K=st2[f'W_{m:g}_{tk}']['Pi'], kappa0=st2[f'W_{m:g}_{tk}']['kappa0'], growth=st2[f'W_{m:g}_{tk}']['growth']) for tk in ('p', 'x')} for m in MS}
S3['pass'] = bool(all(S3[m][tk]['K'] > 0 and S3[m][tk]['kappa0'] > 0 and S3[m][tk]['growth'] is None for m in MS for tk in ('p', 'x')))
S4 = dict(speeds={k: v for k, v in fl.items() if k.startswith('W')}); S4['pass'] = bool(all(abs(v - 1) <= 0.01 for v in S4['speeds'].values()))
out = dict(S1=S1, S2=S2, S3=S3, S4=S4, stage1=st1, stage2=st2, flat_speed=fl, cpu_h=sum(r['cpu_s'] for r in R) / 3600)
(OUT / 'EX-GC105_results.json').write_text(json.dumps(out, indent=1, default=str) + '\n')
for k in ('S1', 'S2', 'S3', 'S4'): print(k, out[k])
for k, v in st1.items(): print('S1', k, {a: round(b, 6) for a, b in v.items()})
for k, v in st2.items(): print('S2', k, {a: (round(b, 6) if isinstance(b, float) else b) for a, b in v.items()})
print('flat', fl, 'cpu_h', out['cpu_h'])

"""EX-GC233 scorer: shear kappa = (d2_cos + d2_sin - d2_uni)/(-k^2 V), long wave (4/3, -1/3) from n = 1, 2; mean +- SE over networks; frozen Q1-Q3."""
import json, glob, numpy as np
from pathlib import Path
R = Path(__file__).resolve().parents[1] / 'results/EX-GC233'; KEYS = ['fermion', 'fermion_holonomy', 'boson', 'pair_plain', 'pair_holonomy', 'scalar']
def kap(x, key, n):
    d = x['d2']; b = np.array(x['box']); k2 = (2 * np.pi * n / b[2]) ** 2; V = b.prod(); return (d[f'tt1_cos{n}'][key] + d[f'tt1_sin{n}'][key] - d['tt1_uni'][key]) / (-k2 * V)
def lw(x, key): return 4 / 3 * kap(x, key, 1) - 1 / 3 * kap(x, key, 2)
out = {}
for r in ('0.5', '1.0'):
    xs = [json.loads(Path(p).read_text()) for p in sorted(glob.glob(str(R / 'records' / f'r{r}_s*.json')))]; xs = [x for x in xs if not x['incomplete']]
    ms = lambda f: [float(np.mean([f(x) for x in xs])), float(np.std([f(x) for x in xs], ddof=1) / np.sqrt(len(xs)))]
    out[r] = dict(n=len(xs), **{k: dict(n1=ms(lambda x: kap(x, k, 1)), n2=ms(lambda x: kap(x, k, 2)), long=ms(lambda x: lw(x, k))) for k in KEYS}, cpu_core_h=sum(x['cpu_s'] for x in xs) / 3600)
a, b = out['1.0']['pair_holonomy']['long'], out['0.5']['pair_holonomy']['long']; q = b[0] / a[0]
out['forecasts'] = dict(Q1=bool(a[0] > 2 * a[1]), Q2=bool(.8 <= q <= 1.25), Q2_ratio=q, Q3=bool(a[0] * 2 <= .107))
(R / 'EX-GC233_score.json').write_text(json.dumps(out, indent=1) + '\n')
for r in ('0.5', '1.0'):
    print('r', r, out[r]['n'], {k: '%.5f(%.5f)' % tuple(out[r][k]['long']) for k in KEYS})
print(out['forecasts'])

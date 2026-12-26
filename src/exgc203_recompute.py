"""EX-GC203 separate check.  (1) Re-reads the raw records with plain Python arithmetic and its own formulas.  (2) Size ripple WITHOUT the squeeze correction: each network gets its
own unknown constant, removed by differences between waves: kappa = [S(3) - S(1)] / [12 V (k3^2 - k1^2)], S = cos + sin.  (3) A lattice identity: on a regular 4D grid the same
scalar formula must reproduce the Fourier determinant.  python src/exgc203_recompute.py"""
import json, math, statistics as st
from pathlib import Path
import numpy as np
R = Path(__file__).resolve().parents[1] / 'results/EX-GC203'; rec = [json.loads(p.read_text()) for p in sorted((R / 'records').glob('s*.json'))]; V = math.prod(rec[0]['box']); k2 = [(2 * math.pi * n / rec[0]['box'][2]) ** 2 for n in (1, 2, 3)]; S = json.loads((R / 'EX-GC203_score.json').read_text()); out = {}
ms = lambda x: [st.fmean(x), st.stdev(x) / len(x) ** .5]; w = [1 / e ** 2 for e in (.096, .017, .015)]; sw, sx, sxx = sum(w), sum(a * b for a, b in zip(w, k2)), sum(a * b * b for a, b in zip(w, k2)); line = [a * (sxx - b * sx) / (sw * sxx - sx * sx) for a, b in zip(w, k2)]
for i, m in enumerate(rec[0]['masses'] + ['cells']):
    sh, sz, df = [], [], []
    for q in rec:
        d = {c: v[i] for c, v in q['d2'].items()}; u = [-(d[f'tt1_cos{n}'] + d[f'tt1_sin{n}'] - d['tt1_uni']) / k2[n - 1] / V for n in (1, 2)]; sh.append((4 * u[0] - u[1]) / 3); c0 = d['squeeze'] + 4 * q['d1']['squeeze'][i]
        s = [d[f'conf1_cos{n}'] + d[f'conf1_sin{n}'] for n in (1, 2, 3)]; sz.append(sum(l * (a - c0) / (12 * V * b) for l, a, b in zip(line, s, k2))); df.append((s[2] - s[0]) / (12 * V * (k2[2] - k2[0])))
    key = 'cells (sum ln V)' if m == 'cells' else f'scalar m={m}'; out[key] = dict(shear=ms(sh), size=ms(sz), size_no_squeeze=ms(df), scorer_shear=S[key]['shear'], scorer_size=S[key]['size'])
L = 6; p = 2 * np.pi * np.arange(L) / L; lam = sum(np.meshgrid(*[2 - 2 * np.cos(p)] * 4)).ravel(); I = np.arange(L ** 4).reshape([L] * 4); K = np.zeros((L ** 4,) * 2)
for a in range(4): j = np.roll(I, -1, a).ravel(); i = I.ravel(); np.add.at(K, (i, j), -1.); np.add.at(K, (j, i), -1.)
np.fill_diagonal(K, 8 + .36); out['grid_logdet'] = [float(np.linalg.slogdet(K)[1]), float(np.log(lam + .36).sum())]
(R / 'EX-GC203_recompute.json').write_text(json.dumps(out, indent=1)); print(json.dumps(out, indent=1))

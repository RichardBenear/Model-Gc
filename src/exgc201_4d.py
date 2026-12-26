"""EX-GC201 amendment 1 (post hoc): the 4D random-network tensor-ripple records read flavour by flavour.  Stored 'flav' = d^2 ln|det(D+m)|/d eps^2.
Einstein form: d^2/d eps^2 of integral sqrt(g) R = -k^2 V/2 for tt1 (checked symbolically in exgc201_recompute.py).  kappa = 1/(16 pi G) > 0 = attraction.
A uniform (no-wave) cost drops out of the difference of the two wavelengths.  python src/exgc201_4d.py"""
import json, glob
from pathlib import Path
import numpy as np
R = Path(__file__).resolve().parents[1]; res = {}
def load(pat):
    a = []
    for f in sorted(glob.glob(str(R / pat))):
        o = json.loads(Path(f).read_text())['out']; assert not o['incomplete']; a.append([np.add(o['ch'][f'cos{n}']['flav'], o['ch'][f'sin{n}']['flav']) / 2 for n in (1, 2)])
    return np.array(a)                                                                    # sample, wave number, mass
ms = lambda x: (x.mean(0), x.std(0, ddof=1) / len(x) ** .5)
P4 = [.3, .6, .9, 1.2]; POS = [.075, .15, .225, .3, .45, .6, .9, 1.2, 1.8, 2.4]; NEG = [.3] + [-m for m in POS[:8]]
for tag, L, pat, M in (('Poisson L8', 8, 'results/EX-GC149/records/D_L8_P_*', P4), ('Poisson L12', 12, 'results/EX-GC148/records/D*', P4),
                       ('hard-core L8 +m', 8, 'results/EX-GC152/records/D_L8_H085*', POS), ('hard-core L8 -m', 8, 'results/EX-GC153/records/D_L8_H085*', NEG)):
    a = load(pat); I = [-(2 * np.pi * n / L) ** 2 * L ** 4 / 2 for n in (1, 2)]; row = dict(samples=len(a), masses=M)
    for nm, v in (('n1', a[:, 0]), ('n2', a[:, 1]), ('kappa_n1', a[:, 0] / I[0]), ('kappa_n2', a[:, 1] / I[1]), ('kappa_diff', (a[:, 1] - a[:, 0]) / (I[1] - I[0]))): m, s = ms(v); row[nm] = dict(mean=m.tolist(), se=s.tolist())
    row['ratio_n2_n1'] = (a[:, 1].mean(0) / a[:, 0].mean(0)).tolist(); res[tag] = row
    j = M.index(.3) if '+' in tag or 'P' in tag else M.index(-.3)
    print(tag, len(a), 'm', M[j], {k: '%.4g +- %.2g' % (v['mean'][j], v['se'][j]) for k, v in row.items() if isinstance(v, dict)}, 'n2/n1 %.2f' % row['ratio_n2_n1'][j], '| kappa_diff over masses', np.round(row['kappa_diff']['mean'], 4))
u = np.array([json.loads(Path(f).read_text())['out']['ch']['uni']['flav'] for f in sorted(glob.glob(str(R / 'results/EX-GC151/records/L8_P_*')))]); m, s = ms(u)
res['uniform Poisson L8'] = dict(samples=len(u), mean=m.tolist(), se=s.tolist()); print('uniform', m.round(1), s.round(1))
(R / 'results/EX-GC201/EX-GC201_4d.json').write_text(json.dumps(res, indent=1))

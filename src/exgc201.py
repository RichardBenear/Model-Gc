"""EX-GC201 (desk): EX-GC140's raw records scored flavour by flavour instead of as a balanced sum.  F = ln|det|; Delta = [F(+eps) + F(-eps)]/2 - F(0) at equal volume;
Newton coefficient kappa = Delta / integral sqrt(g) R, kappa > 0 = attraction.  python src/exgc201.py"""
import json, glob
from pathlib import Path
import numpy as np
REC = Path(__file__).resolve().parents[1] / Path('results/EX-GC140/records'); OUT = Path(__file__).resolve().parents[1] / Path('results/EX-GC201'); MS = ('0.3', '0.6', '0.9', '1.2')
geo = [json.loads(Path(p).read_text()) for p in glob.glob(str(REC / 'gate_*.json'))][0]['out']['geo']; res = {}
def data(L, n, c, m):
    d = []
    for p in sorted(REC.glob(f'lat_L{L}_n{n}_*.json')):
        r = json.loads(p.read_text())
        if 'error' in r or any(v.get('inc', 0) for v in r['out'].values()): continue
        o = r['out']; d.append((o[f'{c}_0.5']['F'][m] + o[f'{c}_-0.5']['F'][m]) / 2 - o['0']['F'][m])
    return np.array(d)
def cont(L, n, c, m): o = json.loads((REC / f'cont_L{L}_n{n}_0013.json').read_text())['out']; return (o[f'{c}_0.5'][m] + o[f'{c}_-0.5'][m]) / 2 - o['0'][m]
for m in MS:
    row = {}
    for L, n, c in ((12, 0, 'tt1'), (12, 1, 'tt1'), (16, 1, 'tt1'), (12, 1, 'conf1'), (16, 1, 'conf1')):
        d = data(L, n, c, m); se = d.std(ddof=1) / len(d) ** .5; q = dict(n=len(d), mean=d.mean(), se=se, z=d.mean() / se, per_volume=d.mean() / L ** 3, per_volume_se=se / L ** 3)
        if n: I = (geo[f'L{L}_n{n}_{c}']['0.5']['I_R'] + geo[f'L{L}_n{n}_{c}']['-0.5']['I_R']) / 2; q.update(I_R=I, kappa=d.mean() / I, kappa_se=se / abs(I))
        row[f'L{L}_n{n}_{c}'] = q
    for ch in ('tt1', 'conf1'): k = [row[f'L{L}_n1_{ch}'] for L in (12, 16)]; w = np.array([x['kappa_se'] ** -2 for x in k]); v = np.array([x['kappa'] for x in k]); row[f'kappa_{ch}'] = dict(value=(w * v).sum() / w.sum(), se=w.sum() ** -.5, z=(w * v).sum() / w.sum() ** .5)
    res[m] = row
res['T2'] = bool(all(abs(res[m]['L12_n0_tt1']['z']) <= 3 for m in MS)); res['T3'] = bool(all(abs(res[m]['kappa_tt1']['z']) < 3 for m in MS))
# mass-difference (common roughness removed): kappa(m1) - kappa(m2), needs no PV weights
res['differences'] = {f'{a}-{b}': {k: dict(mean=float((x := data(*k_, a) - data(*k_, b)).mean()), se=float(x.std(ddof=1) / len(x) ** .5)) for k, k_ in (('L12_tt', (12, 1, 'tt1')), ('L16_tt', (16, 1, 'tt1')), ('L12_conf', (12, 1, 'conf1')), ('L16_conf', (16, 1, 'conf1')), ('L12_uniform', (12, 0, 'tt1')))} for a, b in (('0.3', '0.6'), ('0.3', '1.2'))}
OUT.mkdir(exist_ok=True); (OUT / 'EX-GC201_perflavour.json').write_text(json.dumps(res, indent=1, default=float))
for m in MS:
    print(m, {k: (round(v['mean'], 3), round(v['se'], 3), round(v['z'], 1)) for k, v in res[m].items() if 'mean' in v}, {k: (f"{v['value']:.2e}", f"{v['se']:.1e}", round(v['z'], 1)) for k, v in res[m].items() if 'value' in v})
print(res['T2'], res['T3']); print(json.dumps(res['differences'])); print({k: v['I_R'] for k, v in res['0.3'].items() if 'I_R' in v})

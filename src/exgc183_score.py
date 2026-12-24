"""EX-GC183 scorer: applies the forecasts frozen in the explore/LOG.md row (commit f66daef0) unchanged.
python src/exgc183_score.py -> results/EX-GC183/EX-GC183_score.json"""
import json
from pathlib import Path
import numpy as np
se = lambda v: float(np.std(v, ddof=1) / np.sqrt(len(v)))
def part(name):
    r = json.loads(Path(f'results/EX-GC183/EX-GC183_{name}.json').read_text()); out = dict(m=r['m'], kind=r['kind'])
    Rs = sorted({v['R'] for v in r['ent'].values()}); means = []
    for R in Rs:
        S = [np.mean(list(v['S'].values())) for v in r['ent'].values() if v['R'] == R]; means.append(np.mean(S) / (np.pi * R * R))
    B_ = np.c_[np.ones(len(Rs)), 2 / np.array(Rs, float)]; eta, c = np.linalg.lstsq(B_, np.array(means), rcond=None)[0]
    out['eta'] = float(eta); out['S_over_A'] = dict(zip(map(str, Rs), map(float, means)))
    Bs = {}; uni = []
    for key, v in r['B'].items():
        for pol in ('cross', 'plus'):
            d1, d2 = v[pol]['0.01'], v[pol]['0.005']; k1, k2 = d1['1']['k'], d1['2']['k']
            p0 = [(4 * d2[n]['P'] - d1[n]['P']) / 3 / v['V'] for n in ('1', '2')]
            Bv, Cv = np.linalg.solve(np.array([[2 * k1 ** 2, k1 ** 4], [2 * k2 ** 2, k2 ** 4]]), np.array(p0))
            Bs.setdefault(pol, []).append(float(Bv)); uni.append((4 * d2['uni'] - d1['uni']) / 3 / v['V'])
    Bc, Bp = np.array(Bs['cross']), np.array(Bs['plus']); rat = Bc / Bp - 1; Bm = float(np.concatenate([Bc, Bp]).mean())
    out.update(B_cross=Bc.tolist(), B_plus=Bp.tolist(), cross_over_plus_minus1=(float(rat.mean()), se(rat)), B=Bm, inv4G=16 * np.pi * Bm,
               R=float(eta / (16 * np.pi * Bm)), uniform_per_V=float(np.mean(np.abs(uni))), uniform_signed=[float(u) for u in uni], cpu_core_h=r['cpu_s'] / 3600)
    return out
P = {n: part(n) for n in ('kernel_m0.5', 'kernel_m1.0', 'fem_m1.0')}
ka, kb, fb = P['kernel_m0.5'], P['kernel_m1.0'], P['fem_m1.0']
out = dict(parts=P,
           H0=all(min(v['B_cross'] + v['B_plus']) > 0 for v in P.values()),
           H1=dict(kernel_m05=ka['uniform_per_V'], kernel_m1=kb['uniform_per_V'], pass_=max(ka['uniform_per_V'], kb['uniform_per_V']) < 0.05),
           H2=all(abs(v['cross_over_plus_minus1'][0]) <= 3 * v['cross_over_plus_minus1'][1] for v in (ka, kb)),
           H3=dict(R_kernel_m05=ka['R'], rel_to_1_94=ka['R'] / 1.94 - 1, pass_=abs(ka['R'] / 1.94 - 1) < 0.15),
           H4=dict(fem=fb['R'] / 1.94 - 1, kernel=kb['R'] / ka['R'] - 1, pass_fem=abs(fb['R'] / 1.94 - 1) < 0.10, pass_kernel=abs(kb['R'] / ka['R'] - 1) < 0.10),
           cpu_core_h=sum(v['cpu_core_h'] for v in P.values()))
Path('results/EX-GC183/EX-GC183_score.json').write_text(json.dumps(out, indent=1) + '\n'); print(json.dumps({k: v for k, v in out.items() if k != 'parts'}, indent=1))
for n, v in P.items(): print(n, {k: v[k] for k in ('eta', 'B', 'R', 'cross_over_plus_minus1', 'uniform_per_V')})

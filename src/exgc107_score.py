"""EX-GC107 scoring (plan S1, P1-P3) -> results/EX-GC107/EX-GC107_results.json.
Our construction; not LaViolette's Model G and not Chain Theory."""
import json, sys
from pathlib import Path
import numpy as np
sys.path.insert(0, str(Path(__file__).resolve().parent))
from exgc107 import CHANNELS, MASSES, Q
ROOT = Path(__file__).resolve().parents[1]; OUT = ROOT / 'results/EX-GC107'; REC = OUT / 'records'
R = [json.loads(p.read_text()) for p in REC.glob('*.json')]
INV = {(r['m'], r['L'], r['a']): r['Pi']['Pi'] for r in R if r['kind'] == 'inv'}
CH = {(r['m'], r['L'], r['a'], r['b']): r for r in R if r['kind'] == 'ch'}
SETS = dict(R1=(1.0, 2.0), R2=(1.5, 2.5)); M0 = 0.5


def tt_inv(m, L):
    a = INV[(m, L, 'xx')]; b = (INV[(m, L, 'xxyy')] - 2 * a) / 2; c = INV[(m, L, 'xy')] / 2; return np.array([a - b, c])


def weights(regs, L):
    A = np.stack([tt_inv(M, L) for M in regs], 1); c = np.linalg.solve(A, -tt_inv(M0, L)); return {M0: 1.0, regs[0]: float(c[0]), regs[1]: float(c[1])}


def secants(w, L, dn, tk):
    out = dict(uniform=sum(c * CH[(m, L, dn, tk)]['uniform']['Pi'] for m, c in w.items()))
    for sch in ('centre', 'smooth'):
        for side in ('temporal', 'spatial'):
            for part in ('Pi', 'contact', 'pair'):
                out[f'{sch}_{side}_{part}'] = sum(c * (CH[(m, L, dn, tk)][sch][side][part] - CH[(m, L, dn, tk)]['uniform'][part]) for m, c in w.items()) / Q ** 2
        T, S = out[f'{sch}_temporal_Pi'], out[f'{sch}_spatial_Pi']; out[f'{sch}_speed'] = float(np.sqrt(S / T)) if S > 0 and T > 0 else None
    return out


tab = {}
for L in (12, 16):
    for nm, w in [('single', {M0: 1.0})] + [(k, None) for k in SETS]:
        if w is None:
            try: w = weights(SETS[nm], L)
            except KeyError: continue
        for dn, tk in CHANNELS:
            if all((m, L, dn, tk) in CH for m in w): tab[f'{nm}_L{L}_{dn}_{tk}'] = dict(weights={f'{m:g}': c for m, c in w.items()}, **secants(w, L, dn, tk))
# per-flavour single rows for reporting
flav = {f'm{m:g}_{dn}_{tk}': secants({m: 1.0}, 12, dn, tk) for m in MASSES for dn, tk in CHANNELS}
pilot = json.loads((ROOT / 'results/EX-GC106/varying_metric_pilot.json').read_text())['rows']
pc = next(r for r in pilot if r['rule'] == 'constant' and r['q'] == 0.02 and r['internal_grid'] == 12)
pv = next(r for r in pilot if r['rule'] == 'varying' and r['q'] == 0.02 and r['internal_grid'] == 12 and r['polarization'] == 'x' and r['direction'] == '111')
s = tab['single_L12_111_x']
S1 = dict(a=max(abs(s['centre_temporal_Pi'] / pc['temporal']['Pi'] - 1), abs(s['centre_spatial_Pi'] / pc['spatial']['Pi'] - 1),
                abs(s['smooth_temporal_Pi'] / pv['temporal']['Pi'] - 1), abs(s['smooth_spatial_Pi'] / pv['spatial']['Pi'] - 1)),
          b=max(abs(v['uniform']) for k, v in tab.items() if not k.startswith('single')),
          c=abs(tab['R1_L16_111_x']['centre_speed'] / tab['R1_L12_111_x']['centre_speed'] - 1) if tab['R1_L16_111_x']['centre_speed'] and tab['R1_L12_111_x']['centre_speed'] else None)
S1['pass'] = bool(S1['a'] <= 1e-9 and S1['b'] <= 1e-10 and S1['c'] is not None and S1['c'] <= 1e-3)
off = [(dn, tk) for dn, tk in CHANNELS if dn != '100']
P1 = {}
for k in SETS:
    for dn, tk in off:
        v = tab[f'{k}_L12_{dn}_{tk}']; P1[f'{k}_{dn}_{tk}'] = dict(centre=v['centre_speed'], smooth=v['smooth_speed'],
                                                                rel=(v['smooth_speed'] / v['centre_speed'] - 1) if v['centre_speed'] and v['smooth_speed'] else None)
for dn, tk in off:
    v = tab[f'single_L12_{dn}_{tk}']; P1[f'single_{dn}_{tk}'] = dict(centre=v['centre_speed'], smooth=v['smooth_speed'], rel=(v['smooth_speed'] / v['centre_speed'] - 1) if v['centre_speed'] and v['smooth_speed'] else None)
P1['pass'] = bool(all(P1[f'{k}_{dn}_{tk}']['rel'] is not None and abs(P1[f'{k}_{dn}_{tk}']['rel']) <= 0.02 for k in SETS for dn, tk in off))
P2 = {f'{k}_{dn}_{tk}': {x: tab[f'{k}_L12_{dn}_{tk}'][f'{x}_Pi'] for x in ('centre_temporal', 'centre_spatial', 'smooth_temporal', 'smooth_spatial')} for k in SETS for dn, tk in CHANNELS}
P2['pass'] = bool(all(min(v.values()) > 0 for v in P2.values() if isinstance(v, dict)))
P3 = {f'{k}_{dn}_{tk}': tab[f'{k}_L12_{dn}_{tk}']['centre_speed'] for k in SETS for dn, tk in off}
P3['pass'] = bool(P2['pass'] and all(v is not None and abs(v - 1) <= 0.05 for v in P3.values() if not isinstance(v, bool)))
out = dict(S1=S1, P1=P1, P2=P2, P3=P3, table=tab, flavours=flav, cpu_h=sum(r['cpu_s'] for r in R) / 3600, n_records=len(R))
(OUT / 'EX-GC107_results.json').write_text(json.dumps(out, indent=1, default=str) + '\n')
for k in ('S1', 'P1', 'P2', 'P3'): print(k, 'pass' if out[k]['pass'] else 'FAIL', {a: b for a, b in out[k].items() if a != 'pass'})
for k, v in tab.items():
    print(k, 'w', v['weights'], 'U %.2e' % v['uniform'], 'cT %.5f cS %.5f sT %.5f sS %.5f' % (v['centre_temporal_Pi'], v['centre_spatial_Pi'], v['smooth_temporal_Pi'], v['smooth_spatial_Pi']),
          'speeds', v['centre_speed'], v['smooth_speed'])
for k, v in flav.items(): print(k, 'U %.4f cT %.5f cS %.5f sT %.5f sS %.5f' % (v['uniform'], v['centre_temporal_Pi'], v['centre_spatial_Pi'], v['smooth_temporal_Pi'], v['smooth_spatial_Pi']))
print('cpu_h', out['cpu_h'])

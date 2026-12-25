"""EX-GC188 scorer: applies the frozen LOG forecasts F1-F10 to results/EX-GC188/EX-GC188_results.json.
python src/exgc188_score.py -> results/EX-GC188/EX-GC188_score.json"""
import json
from pathlib import Path
R = json.loads(Path('results/EX-GC188/EX-GC188_results.json').read_text()); S1, S2 = R['S1'], R['S2']
d = lambda a, b: abs(a - b); rel = lambda a, b: abs(a - b) / max(abs(a), abs(b))
F = {}
F['F1'] = d(S1['light_rest_A']['R1_Gamma'], S1['heavy_rest_A']['R1_Gamma']) < 1e-12 and d(S1['uniform_light']['R1_Gamma'], S1['uniform_heavy']['R1_Gamma']) < 1e-12
import math
F['F2'] = all(d(S1[f'phase_AC_{p:.4f}']['R1_Gamma'], (1 + math.cos(p)) / 8) < 1e-12 for p in (0.0, math.pi / 2, math.pi))
F['F3'] = (rel(S1['light_rest_A']['R2_Gamma'], S1['heavy_rest_A']['R2_Gamma']) > 0.1 and rel(S1['light_rest_A']['R3_Delta'], S1['heavy_rest_A']['R3_Delta']) > 0.1
           and all(abs(S1[c]['R2_Gamma']) < 1e-12 and abs(S1[c]['R3_Delta']) < 1e-12 for c in ('uniform_light', 'uniform_heavy', 'vacuum_shift')))
F['F4'] = (rel(S1['light_rest_A']['R4_Gamma'], S1['heavy_rest_A']['R4_Gamma']) > 0.1 and S1['uniform_light']['R4_Gamma'] > 1e-6
           and d(S1['vacuum_shift']['R4_Gamma'], (4 * R['plan']['eps0']) ** 2) < 1e-10)
mass = dict(R1=False, R2=F['F3'], R3=F['F3'], R4=True); unif = dict(R1=True, R2=False, R3=False, R4=True)
vnull = dict(R1=S1['vacuum_shift']['R1_Gamma'] < 1e-12, R2=True, R3=True, R4=S1['vacuum_shift']['R4_Gamma'] < 1e-12)
F['F5'] = not any(mass[r] and unif[r] and vnull[r] for r in mass)
F['F6'] = d(S1['bound_pair_A']['R2_Gamma'], S1['bound_pair_A']['E'] ** 2) < 1e-10 and d(S1['bound_pair_A']['R2_Gamma'], S1['single_equal_E']['R2_Gamma']) < 1e-10
F['F7'] = all(d(S1['momentum_AB_plus'][q], S1['momentum_AB_minus'][q]) < 1e-12 for q in ('R1_Gamma', 'R2_Gamma', 'R3_Delta', 'R4_Gamma'))
F['F8'] = d(S2['R1_N0_dis']['Z1'], 1) < 1e-12 and d(S2['R1_N0_dis']['Z2'], 1) < 1e-12 and S2['R3_N0_dis']['absZ_mean'] < 0.5
F['F9'] = S2['R1_N2_dis']['r'] > 0.5 and S2['R3_N2_dis']['r'] > 0.5
F['F10'] = {r: S2[f'{r}_N2_dis']['absZ_mean'] < 0.2 and S2[f'{r}_N2_dis']['purity'] < 0.4 for r in ('R1', 'R3')}
F['F10_all'] = all(F['F10'].values())
F['table'] = dict(mass=mass, uniform=unif, vacuum_null=vnull)
F['S2_values'] = {k: dict(r=S2[k]['r'], absZ=S2[k]['absZ_mean'], purity=S2[k]['purity']) for k in ('R1_N2_dis', 'R3_N2_dis')}
Path('results/EX-GC188/EX-GC188_score.json').write_text(json.dumps(F, indent=1)); print(json.dumps(F, indent=1))

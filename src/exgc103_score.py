"""EX-GC103 scoring (plan T1-T5) -> results/EX-GC103/EX-GC103_results.json. K_N from GC102's scored results (same code
path and fit). Our construction; not LaViolette's Model G and not Chain Theory."""
import json
from pathlib import Path
import numpy as np
ROOT = Path(__file__).resolve().parents[1]; OUT = ROOT / 'results/EX-GC103'; REC = OUT / 'records'
MS = (0.2, 0.5); LS = (24, 32); JS = (0, 1, 2, 3, 4, 8)
R = {(r['m'], r['L'], r['j']): r for r in (json.loads(p.read_text()) for p in REC.glob('*.json'))}
for (m, L, j), r in R.items(): r['Pi_ren'] = r['Pi'] - R[(m, L, 0)]['Pi']
G102 = json.loads((ROOT / 'results/EX-GC102/EX-GC102_results.json').read_text())['table']
san = json.loads((OUT / 'sanity.json').read_text())['max_abs']
tab = {}
for m in MS:
    for L in LS:
        kh = np.array([R[(m, L, j)]['khat2'] for j in (1, 2, 3)]); P = np.array([R[(m, L, j)]['Pi_ren'] for j in (1, 2, 3)])
        KT = float(np.polyfit(kh, P, 2)[1]); kt0 = R[(m, L, 0)]['kappa_t']; KN = G102[f'{m:g}_{L}']['K']
        modes = {j: dict(khat2=R[(m, L, j)]['khat2'], Pi=R[(m, L, j)]['Pi'], Pi_ren=R[(m, L, j)]['Pi_ren'], kappa_t=R[(m, L, j)]['kappa_t'],
                         Pi_ren_over_khat2=(R[(m, L, j)]['Pi_ren'] / R[(m, L, j)]['khat2'] if j else None),
                         omega_T=float(np.sqrt(max(R[(m, L, j)]['Pi_ren'], 0) / R[(m, L, j)]['kappa_t'])), pair_gap=R[(m, L, j)]['min_pair_gap']) for j in JS}
        tab[f'{m:g}_{L}'] = dict(K_T=KT, kappa_t0=kt0, c_T=float(np.sqrt(KT / kt0)), K_N=KN, KT_over_KN=KT / KN, Pi0=R[(m, L, 0)]['Pi'],
                                 Pi0_over_KTk1=R[(m, L, 0)]['Pi'] / (KT * R[(m, L, 1)]['khat2']), modes=modes)
T1 = dict(sanity=san, fit_rel=max(abs(r['kappa_t_fit'] / r['kappa_t'] - 1) for r in R.values())); T1['pass'] = bool(san <= 1e-12 and T1['fit_rel'] <= 1e-4)
T2 = dict(min_kt=min(r['kappa_t'] for r in R.values()), min_Pi_ren=min(r['Pi_ren'] for r in R.values() if r['j'] >= 1))
T2['pass'] = bool(T2['min_kt'] > 0 and T2['min_Pi_ren'] > 0)
cT = {m: tab[f'{m:g}_32']['c_T'] for m in MS}; dL = {m: abs(tab[f'{m:g}_32']['c_T'] / tab[f'{m:g}_24']['c_T'] - 1) for m in MS}
T3 = dict(c_T=cT, L_change=dL, pass_=bool(all(abs(v - 1) <= 0.05 for v in cT.values()) and max(dL.values()) < 0.02))
w1 = {m: tab[f'{m:g}_32']['modes'][1]['omega_T'] for m in MS}
T4 = dict(omega_T_j1=w1, threshold={m: 2 * m for m in MS}, pass_=bool(all(w1[m] < 2 * m for m in MS)))
rat = {m: tab[f'{m:g}_32']['KT_over_KN'] for m in MS}; T5 = dict(KT_over_KN=rat, pass_=bool(all(abs(v - 0.25) <= 0.025 for v in rat.values())))
out = dict(T1=T1, T2=T2, T3=T3, T4=T4, T5=T5, table=tab, cpu_h=sum(r['cpu_s'] for r in R.values()) / 3600)
(OUT / 'EX-GC103_results.json').write_text(json.dumps(out, indent=1, default=float) + '\n')
for k in ('T1', 'T2', 'T3', 'T4', 'T5'): print(k, out[k])
for k, v in tab.items():
    print(k, 'K_T %.5f kt0 %.5f c_T %.3f K_N %.4f ratio %.4f Pi0 %.4f Pi0/(K_T k1^2) %.0f' % (v['K_T'], v['kappa_t0'], v['c_T'], v['K_N'], v['KT_over_KN'], v['Pi0'], v['Pi0_over_KTk1']))
    print('   ', ' '.join('j%d P/k2 %.4f w %.3f gap %.3f' % (j, d['Pi_ren_over_khat2'], d['omega_T'], d['pair_gap']) for j, d in v['modes'].items() if j))

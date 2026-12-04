"""EX-GC102 scoring (plan S1-S5) -> results/EX-GC102/EX-GC102_results.json. Our construction; not LaViolette's Model G."""
import json
from pathlib import Path
import numpy as np
ROOT = Path(__file__).resolve().parents[1]; OUT = ROOT / 'results/EX-GC102'; REC = OUT / 'records'
MS = (0.1, 0.2, 0.5); LS = (24, 32); JS = (0, 1, 2, 3, 4, 8)
R = {(r['m'], r['L'], r['j']): r for r in (json.loads(p.read_text()) for p in REC.glob('*.json'))}
A = json.loads((OUT / 'EX-GC102_stageA.json').read_text())
def K(m, L):
    kh = np.array([R[(m, L, j)]['khat2'] for j in (1, 2, 3)]); P = np.array([R[(m, L, j)]['Pi_ren'] for j in (1, 2, 3)]); return float(np.polyfit(kh, P, 2)[1])
tab = {}
for m in MS:
    for L in LS:
        k = K(m, L); kt0 = R[(m, L, 0)]['kappa_t']
        modes = {j: dict(khat2=R[(m, L, j)]['khat2'], Pi_ren=R[(m, L, j)]['Pi_ren'], kappa_t=R[(m, L, j)]['kappa_t'],
                         omega_N=float(np.sqrt(max(R[(m, L, j)]['Pi_ren'], 0) / R[(m, L, j)]['kappa_t'])), pair_gap=R[(m, L, j)]['min_pair_gap']) for j in JS}
        tab[f'{m:g}_{L}'] = dict(K=k, kappa_t0=kt0, c_N=float(np.sqrt(k / kt0)), modes=modes, Pi_ren_j0=R[(m, L, 0)]['Pi_ren'])
S2 = {m: tab[f'{m:g}_32']['K'] for m in (0.2, 0.5)}; S2_pass = abs(S2[0.2] / 4.859 - 1) <= 1e-3 and abs(S2[0.5] / 4.851 - 1) <= 1e-3
S3 = dict(min_kt=min(r['kappa_t'] for r in R.values()), fit_rel=max(abs(r['kappa_t_fit'] / r['kappa_t'] - 1) for r in R.values()))
S3['pass'] = bool(S3['min_kt'] > 0 and S3['fit_rel'] <= 1e-4)
S4 = dict(ratio=tab['0.1_32']['kappa_t0'] / tab['0.5_32']['kappa_t0'], kt0={m: tab[f'{m:g}_32']['kappa_t0'] for m in MS})
S4['kt0_over_m2'] = {m: tab[f'{m:g}_32']['kappa_t0'] / m ** 2 for m in MS}; S4['pass'] = S4['ratio'] < 0.2
cN = {m: tab[f'{m:g}_32']['c_N'] for m in MS}; dL = {m: abs(tab[f'{m:g}_32']['c_N'] / tab[f'{m:g}_24']['c_N'] - 1) for m in MS}
S5 = dict(c_N=cN, L_change=dL); S5['pass'] = bool(cN[0.2] > 1 and cN[0.1] > cN[0.2] > cN[0.5] and max(dL.values()) < 0.02)
out = dict(S1=A['S1_pass'], S2=S2, S2_pass=S2_pass, S3=S3, S4=S4, S5=S5, table=tab, cpu_h=sum(r['cpu_s'] for r in R.values()) / 3600)
(OUT / 'EX-GC102_results.json').write_text(json.dumps(out, indent=1, default=float) + '\n')
print('S1', A['S1_pass'], '| S2', S2_pass, S2, '| S3', S3, '| S4', S4, '| S5', S5)
for k, v in tab.items():
    print(k, 'K %.4f kt0 %.5f c_N %.2f Pi_ren(0) %.1e' % (v['K'], v['kappa_t0'], v['c_N'], v['Pi_ren_j0']),
          ' '.join('j%d w_N %.2f gap %.2f kt %.4f' % (j, d['omega_N'], d['pair_gap'], d['kappa_t']) for j, d in v['modes'].items() if j))

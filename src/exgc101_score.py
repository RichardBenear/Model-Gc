"""EX-GC101 scoring (plan A1-A2, B1-B4, estimators per the implementation notes) -> results/EX-GC101/EX-GC101_results.json.
Our construction; not LaViolette's Model G and not Chain Theory."""
import json
from pathlib import Path
import numpy as np
ROOT = Path(__file__).resolve().parents[1]; OUT = ROOT / 'results/EX-GC101'; REC = OUT / 'records'
MS = (0.1, 0.3, 1.0); LS = (6.0, 8.0, 10.0); NSS = (12, 14, 16, 18, 20, 22)
A = json.loads((OUT / 'EX-GC101_stageA.json').read_text())
C = {}
for Ns in NSS:
    for r in json.loads((REC / f'chain_Ns{Ns}.json').read_text())['cases']:
        C[(Ns, round(r['L'], 6), r['m'], r['shift'])] = r
get = lambda Ns, L, m, sh=False: C[(Ns, round(L, 6), m, sh)]
allp = [r for k, r in C.items() if not k[3]]
B1 = dict(res=max(r['parts'][t]['res'] for r in allp for t in ('vac', 'meson')),
          hf=max(abs(r['Q'][k] - r['Q_fd'][k]) / abs(r['Q'][k]) for r in allp if 'Q_fd' in r for k in r['Q']),
          scal=max(abs(r['scaling_identity'] / r['rel']['E']) for r in allp if 'scaling_identity' in r))
B1['pass'] = bool(B1['res'] <= 1e-9 and B1['hf'] <= 1e-7 and B1['scal'] <= 1e-6)

def deriv(L, m, ns3, sh=False):
    a = np.array([L / n for n in ns3]); E = np.array([get(n, L, m, sh)['rel']['E'] for n in ns3]); p = np.polyfit(a, E, 2)
    return float(-a[-1] * np.polyval(np.polyder(p), a[-1])), float(E[-1])
B2 = {}
for m in MS:
    for L in LS:
        D22, E22 = deriv(L, m, (18, 20, 22)); D18, E18 = deriv(L, m, (14, 16, 18))
        B2[f'm{m:g}_L{L:g}'] = dict(D_over_E_Ns22=D22 / E22, D_over_E_Ns18=D18 / E18, decreasing=abs(D22 / E22) < abs(D18 / E18))
B2_pass = all(abs(v['D_over_E_Ns22']) <= 0.01 and v['decreasing'] for v in B2.values())

def cont(L, m, f, sh=False):
    ns = (16, 18, 20, 22); a = np.array([L / n for n in ns]); y = np.array([f(get(n, L, m, sh)) for n in ns])
    return float(np.polyfit(a, y, 2)[-1])
def inf(vals):
    x = np.array([1 / L ** 2 for L in LS]); y = np.array(vals); p = np.polyfit(x, y, 1); return float(p[1]), float(p[0]), float(np.abs(np.polyval(p, x) - y).max())
lim = {}
for m in MS:
    d = {}
    for key, f in (('E', lambda r: r['rel']['E']), ('W', lambda r: r['rel']['W']), ('Q0', lambda r: r['Q']['c0']), ('Q1', lambda r: r['Q']['c1']), ('Q2', lambda r: r['Q']['c2'])):
        cL = [cont(L, m, f) for L in LS]; X, k, res = inf(cL); d[key] = dict(cont_L=cL, inf=X, kappa=k, fit_res=res)
    d['Eshift'] = dict(cont_L=[cont(L, m, lambda r: r['rel']['E'], True) for L in LS])
    d['Q0_over_M'] = d['Q0']['inf'] / d['E']['inf']; d['kappaQ_over_3kappaE'] = d['Q0']['kappa'] / (3 * d['E']['kappa'])
    d['W_over_E'] = d['W']['inf'] / d['E']['inf']
    for c in (0, 1, 2): d[f'Qc{c}_over_M'] = d[f'Q{c}']['inf'] / d['E']['inf']
    lim[f'{m:g}'] = d
B3_pass = all(abs(v['Q0_over_M'] - 1) <= 0.02 for v in lim.values())
eta = {f'c{c}': lim['0.1'][f'Qc{c}_over_M'] - lim['1'][f'Qc{c}_over_M'] for c in (0, 1, 2)}
identity = max(abs(r['Q']['c2'] - r['Q']['c0'] - 2 * r['rel']['W']) for r in allp)
B4 = dict(eta=eta, ratio=abs(eta['c2']) / abs(eta['c0']), identity_max=identity, W_over_E_max=max(v['W_over_E'] for v in lim.values()))
B4['pass'] = bool(identity <= 1e-12 and B4['W_over_E_max'] >= 0.1 and B4['ratio'] >= 10)
out = dict(A1=A['A1_pass'], A2=A['A2_pass'], B1=B1, B2=B2, B2_pass=B2_pass, B3_pass=B3_pass, B4=B4, limits=lim,
           cpu_h=sum(json.loads((REC / f'chain_Ns{n}.json').read_text())['cpu_s'] for n in NSS) / 3600)
(OUT / 'EX-GC101_results.json').write_text(json.dumps(out, indent=1, default=float) + '\n')
print('A', out['A1'], out['A2'], '| B1', B1); print('B2', B2_pass); [print(' ', k, {kk: (round(vv, 4) if isinstance(vv, float) else vv) for kk, vv in v.items()}) for k, v in B2.items()]
print('B3', B3_pass)
for m, v in lim.items():
    print(' m', m, 'E_c(L)', [round(x, 4) for x in v['E']['cont_L']], 'Eshift_c(L)', [round(x, 4) for x in v['Eshift']['cont_L']], 'M_inf %.4f kE %.3f res %.1e' % (v['E']['inf'], v['E']['kappa'], v['E']['fit_res']),
          'Q0_c(L)', [round(x, 4) for x in v['Q0']['cont_L']], 'Q0_inf %.4f Q0/M %.4f kQ/3kE %.3f W/E %.3f Q2/M %.3f' % (v['Q0']['inf'], v['Q0_over_M'], v['kappaQ_over_3kappaE'], v['W_over_E'], v['Qc2_over_M']))
print('B4', B4)

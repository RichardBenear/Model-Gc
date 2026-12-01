"""EX-GC79 summary: R0(lambda, h), lambda*(h), the registered convergence fits, P1-P9 and checks. EXPLORATORY."""
import json, math
from pathlib import Path
import numpy as np
R = Path(__file__).resolve().parents[1] / 'results/EX-GC79'; g = 1 / math.sqrt(1 - 0.2 ** 2); K = '0.005'; HS = (0.2, 0.15, 0.12, 0.1)
ld = lambda h, j, d=9.6, Lm=None: json.loads((R / f'h{h:g}_d{d:g}_L{(Lm or d / 2 + 7.2):g}_{j}.json').read_text())
lo = lambda r, k=K: r['F_grav'][k][0]
out = {'h': {}}
for h in HS:
    r = {j: ld(h, j) for j in ('rest', 'mov4', 'mov3', 's_rest', 's_mov4', 's_mov3')}
    R4, R3 = lo(r['mov4']) / lo(r['rest']) * g, lo(r['mov3']) / lo(r['rest']) * g
    Q0 = r['rest']['charges']['Q'][0]; newton = r['rest']['kappa'] * Q0 ** 2 / (4 * math.pi * 9.6 ** 2)
    out['h'][f'{h:g}'] = dict(R4=R4, R3=R3, slope=R4 - R3, lam_star=4 + (R4 - 1) / abs(R4 - R3), rest_over_newton=lo(r['rest']) / newton,
        single_over_pair={j: lo(r['s_' + j]) / lo(r[j]) for j in ('rest', 'mov4', 'mov3')},
        upper_over_lower={j: -r[j]['F_grav'][K][1] / lo(r[j]) for j in ('rest', 'mov4', 'mov3')},
        R4_baseline_subtracted=(lo(r['mov4']) - lo(r['s_mov4'])) / (lo(r['rest']) - lo(r['s_rest'])) * g,
        C1=max(max(x['residuals'][-1]) for x in r.values()),
        C2=max(abs(x['F_grav']['0.01'][0] / lo(x) - 1) for x in r.values()),
        maxrss_GB=max(x['maxrss_GB'] for x in r.values()), cpu_h=sum(x['cpu_s'] for x in r.values()) / 3600)
H = np.array(HS); fit = {}
for lab in ('R4', 'R3'):
    y = np.array([out['h'][f'{h:g}'][lab] for h in HS])
    a2 = np.linalg.lstsq(np.vstack([np.ones(4), H ** 2]).T, y, rcond=None)[0]
    a24 = np.linalg.lstsq(np.vstack([np.ones(4), H ** 2, H ** 4]).T, y, rcond=None)[0]
    fit[lab] = dict(h2=a2.tolist(), h2h4=a24.tolist())
out['fit'] = fit
Rinf4, Rinf3 = fit['R4']['h2'][0], fit['R3']['h2'][0]; lam_inf = 4 + (Rinf4 - 1) / abs(Rinf4 - Rinf3)
out['extrap'] = dict(R4_inf=Rinf4, R3_inf=Rinf3, lam_star_inf=lam_inf, R4_inf_h2h4=fit['R4']['h2h4'][0])
# part D, velocity preparation (h = 0.2)
v4, v3, r0 = ld(0.2, 'v_mov4'), ld(0.2, 'v_mov3'), ld(0.2, 'rest')
out['velocity'] = dict(R4_sum=lo(v4) / lo(r0) * g, R4_prod=out['h']['0.2']['R4'], diff=lo(v4) / lo(r0) * g - out['h']['0.2']['R4'])
# part C, separations (h = 0.2, box 12.8)
sep = {}
for d in (8.0, 9.6, 11.2):
    p, s = ld(0.2, 'rest', d, 12.8), ld(0.2, 's_rest', d, 12.8); Q0 = p['charges']['Q'][0]
    sep[f'{d:g}'] = dict(pair=lo(p), single=lo(s), excess=lo(p) - lo(s), over_newton=(lo(p) - lo(s)) / (p['kappa'] * Q0 ** 2 / (4 * math.pi * d ** 2)))
ds = np.array([8.0, 9.6, 11.2]); ex = np.array([sep[f'{d:g}']['excess'] for d in ds])
out['separation'] = dict(points=sep, exponent=float(np.polyfit(np.log(ds), np.log(ex), 1)[0]),
                         box_check=lo(ld(0.2, 'rest', 9.6, 12.8)) / lo(r0) - 1)
hh = out['h']
out['P'] = dict(
    P1=dict(value={k: v['R4'] - 1 for k, v in hh.items()}, pass_=all(abs(v['R4'] - 1) <= 0.004 for v in hh.values())),
    P2=dict(value=lam_inf, pred='4.00 +- 0.05', pass_=abs(lam_inf - 4) <= 0.05),
    P3=dict(value=Rinf4, pred='1.000 +- 0.002', pass_=abs(Rinf4 - 1) <= 0.002),
    P4=dict(value={k: v['rest_over_newton'] for k, v in hh.items()}, pass_=all(abs(v['rest_over_newton'] - 0.95) <= 0.04 for v in hh.values())),
    P5=dict(value={k: v['slope'] for k, v in hh.items()}, pass_=all(abs(v['slope'] + 0.039) <= 0.004 for v in hh.values())),
    P6=dict(value={k: max(abs(x) for x in v['single_over_pair'].values()) for k, v in hh.items()}, pass_=all(max(abs(x) for x in v['single_over_pair'].values()) <= 0.03 for v in hh.values())),
    P7=dict(value=out['separation']['exponent'], pass_=abs(out['separation']['exponent'] + 2) <= 0.2),
    P8=dict(value=out['velocity']['diff'], pass_=abs(out['velocity']['diff']) <= 0.001),
    P9=dict(value={k: max(abs(x - 1) for x in v['upper_over_lower'].values()) for k, v in hh.items()}, pass_=all(max(abs(x - 1) for x in v['upper_over_lower'].values()) <= 0.01 for v in hh.values())))
(R / 'summary.json').write_text(json.dumps(out, indent=1, default=bool) + '\n'); print(json.dumps(out, indent=1, default=bool))

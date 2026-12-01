"""EX-GC78 summary: R0(lambda) = F_grav(mov, lambda) / F_grav(rest) * gamma, lambda*, h^2 ratio, P1-P5, C1-C3. EXPLORATORY."""
import json, math
from pathlib import Path
R = Path(__file__).resolve().parents[1] / 'results/EX-GC78'; g = 1 / math.sqrt(1 - 0.2 ** 2); K = '0.005'
out = {}
for h in ('0.2', '0.15'):
    try:
        r = {j: json.loads((R / f'h{h}_{j}.json').read_text()) for j in ('rest', 'mov4', 'mov3')}
    except FileNotFoundError:
        continue
    Fg = {j: r[j]['F_grav'][K] for j in r}; R4, R3 = Fg['mov4'] / Fg['rest'] * g, Fg['mov3'] / Fg['rest'] * g
    Q0 = r['rest']['charges']['Q'][0]; d = r['rest']['d']; newton = r['rest']['kappa'] * Q0 ** 2 / (4 * math.pi * d ** 2)
    out[f'h{h}'] = dict(F_grav=Fg, R4=R4, R3=R3, slope=R4 - R3, lam_star=4 + (R4 - 1) / abs(R4 - R3), newton=newton,
                        rest_over_newton=Fg['rest'] / newton, d=d,
                        C1={j: max(r[j]['residuals'][-1]) for j in r},
                        C2={j: abs(r[j]['F_grav']['0.01'] / r[j]['F_grav'][K] - 1) for j in r},
                        C3={j: [abs(r[j]['F_on']['0.01'] / r[j]['F_on'][K] - 1), abs(r[j]['F_off']['0.01'] / r[j]['F_off'][K] - 1)] for j in r},
                        rest_source=r['rest']['rest_source'], cpu_h=sum(r[j]['cpu_s'] for j in r) / 3600)
if 'h0.2' in out:
    a = out['h0.2']
    out['P1'] = dict(value=a['lam_star'], pred=4.186, tol=0.06, pass_=abs(a['lam_star'] - 4.186) <= 0.06)
    out['P2'] = dict(value=a['R4'], band=[1.006, 1.018], pass_=1.006 <= a['R4'] <= 1.018, H_GR=abs(a['R4'] - 1) <= 0.004)
if 'h0.2' in out and 'h0.15' in out:
    q = (out['h0.15']['R4'] - 1) / (out['h0.2']['R4'] - 1)
    out['P3'] = dict(value=q, pred=0.56, tol=0.15, pass_=abs(q - 0.56) <= 0.15)
out['P4'] = {k: dict(value=v['rest_over_newton'], pass_=abs(v['rest_over_newton'] - 0.93) <= 0.05) for k, v in out.items() if k.startswith('h')}
out['P5'] = {k: dict(value=v['slope'], pass_=abs(v['slope'] + 0.038) <= 0.006) for k, v in list(out.items()) if k.startswith('h')}
(R / 'summary.json').write_text(json.dumps(out, indent=1, default=bool) + '\n'); print(json.dumps(out, indent=1, default=bool))

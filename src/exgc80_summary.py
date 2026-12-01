"""EX-GC80 summary: paired old/new R0 per stage and h, refits of 79's extrapolation, separation, box and field-strength
readings, P1-P6. EXPLORATORY."""
import json, math
from pathlib import Path
import numpy as np
R = Path(__file__).resolve().parents[1]; O = R / 'results/EX-GC80'; g = 1 / math.sqrt(1 - 0.04); K = '0.005'; HS = (0.2, 0.15, 0.12, 0.1)
lo = lambda r: r['F_grav'][K][0]


def trio(d, h, dist=9.6, Lm=12.0):
    r = {j: json.loads((d / f'h{h:g}_d{dist:g}_L{Lm:g}_{j}.json').read_text()) for j in ('rest', 'mov4', 'mov3')}
    R4, R3 = lo(r['mov4']) / lo(r['rest']) * g, lo(r['mov3']) / lo(r['rest']) * g; Q0 = r['rest']['charges']['Q'][0]
    return dict(R4=R4, R3=R3, slope=R4 - R3, lam_star=4 + (R4 - 1) / abs(R4 - R3),
                rest_over_newton=lo(r['rest']) / (r['rest']['kappa'] * Q0 ** 2 / (4 * math.pi * dist ** 2)), F_rest=lo(r['rest']))


def extrap(vals):
    H = np.array(HS); out = {}
    for lab in ('R4', 'R3'):
        y = np.array([vals[h][lab] for h in HS]); a = np.linalg.lstsq(np.vstack([np.ones(4), H ** 2]).T, y, rcond=None)[0]
        out[lab] = dict(inf=float(a[0]), coef=float(a[1]), max_resid=float(abs(y - a[0] - a[1] * H ** 2).max()))
    out['lam_star_inf'] = 4 + (out['R4']['inf'] - 1) / abs(out['R4']['inf'] - out['R3']['inf']); return out


final = {float(k): v for k, v in json.loads((O / 'final_stage.json').read_text()).items()}
st = {0: {h: trio(R / 'results/EX-GC79', h) for h in HS}}
for s in (1, 2, 3):
    st[s] = {h: trio(O / f'A_s{s}_LF16.2_G0.01', h) for h in HS if (O / f'A_s{s}_LF16.2_G0.01' / f'h{h:g}_d9.6_L12_rest.json').exists()}
knots = {f'{h:g}': {s: json.loads(((R / f'results/EX-GC79/rest_h{h:g}.json') if s == 0 else O / f'knot_h{h:g}_s{s}.json').read_text())
                    for s in (0, 1, 2, 3) if s == 0 or (O / f'knot_h{h:g}_s{s}.json').exists()} for h in HS}
fin = {h: st[final[h]][h] for h in HS}
out = dict(final_stage={f'{h:g}': final[h] for h in HS},
           stages={s: {f'{h:g}': v for h, v in st[s].items()} for s in st},
           knots={h: {s: dict(E=k['E'], E2_over_E4=k['E2'] / k['E4'], Q_over_E_flat=2 * k['E4'] / k['E'], grad=k['projected_gradient_max'],
                              iterations=k.get('cumulative_iterations', 300)) for s, k in v.items()} for h, v in knots.items()},
           dR4_final_minus_79={f'{h:g}': fin[h]['R4'] - st[0][h]['R4'] for h in HS},
           extrap_79=extrap(st[0]), extrap_final=extrap(fin))
sB = final[0.15]; B = O / f'B_s{sB}_LF16.2_G0.01'
sep = {d: trio(B, 0.15, d, 13.2) for d in (8.4, 9.6, 12.0)}
out['separation'] = {f'{d:g}': v for d, v in sep.items()}
out['box'] = trio(O / f'C_s{sB}_LF21_G0.01', 0.15, 12.0, 13.2); out['weak'] = trio(O / f'C_s{sB}_LF16.2_G0.005', 0.15, 9.6, 13.2)
ef = out['extrap_final']; dsep = sep[12.0]['R4'] - sep[8.4]['R4']
ds = np.array([8.4, 9.6, 12.0]); a = np.polyfit(1 / ds ** 2, [sep[d]['R4'] for d in ds], 1)
out['separation_fit'] = dict(R4_d_inf=float(a[1]), coef=float(a[0]))
out['P'] = dict(
    P1=dict(value=out['dR4_final_minus_79'], pred='+0.0007 +- 0.0007 at h = 0.1; within +-0.0007 at 0.2, 0.15, 0.12',
            pass_=abs(out['dR4_final_minus_79']['0.1'] - 0.0007) <= 0.0007 and all(abs(out['dR4_final_minus_79'][k]) <= 0.0007 for k in ('0.2', '0.15', '0.12'))),
    P2=dict(value=ef['R4']['inf'], pred='0.995 +- 0.0015', pass_=abs(ef['R4']['inf'] - 0.995) <= 0.0015),
    P3=dict(value=ef['lam_star_inf'], pred='3.88 +- 0.06', pass_=abs(ef['lam_star_inf'] - 3.88) <= 0.06),
    P4=dict(value=dsep, pred='|R4(12.0) - R4(8.4)| <= 0.0015', pass_=abs(dsep) <= 0.0015),
    P5=dict(value=dict(box=out['box']['R4'] - sep[12.0]['R4'], weak=out['weak']['R4'] - sep[9.6]['R4']), pred='each within +-0.0005',
            pass_=abs(out['box']['R4'] - sep[12.0]['R4']) <= 5e-4 and abs(out['weak']['R4'] - sep[9.6]['R4']) <= 5e-4),
    P6=dict(value={k: v['rest_over_newton'] for k, v in out['separation'].items()}, pred='spread <= 0.01',
            pass_=max(v['rest_over_newton'] for v in sep.values()) - min(v['rest_over_newton'] for v in sep.values()) <= 0.01))
out['P_all'] = {k: v['pass_'] for k, v in out['P'].items()}
(O / 'summary.json').write_text(json.dumps(out, indent=1, default=bool) + '\n'); print(json.dumps(out, indent=1, default=bool))

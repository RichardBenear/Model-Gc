"""EX-GC81 summary: frozen-forecast test, per-h G extrapolation, the joint (h, G) fit, lapse/shift split, P1-P6. EXPLORATORY."""
import json, math
from pathlib import Path
import numpy as np
R = Path(__file__).resolve().parents[1]; g = 1 / math.sqrt(0.96); K = '0.005'; HS = (0.2, 0.15, 0.12, 0.1); GS = (0.01, 0.005, 0.0025)
lo = lambda r: r['F_grav'][K][0]
def d_of(G, part='A'):
    return R / ('results/EX-GC80/A_s2_LF16.2_G0.01' if (G == 0.01 and part == 'A') else f'results/EX-GC81/{part}_s2_LF16.2_G{G:g}')
def trio(dd, h, Lm=12.0):
    r = {j: json.loads((dd / f'h{h:g}_d9.6_L{Lm:g}_{j}.json').read_text()) for j in ('rest', 'mov4', 'mov3')}
    R4, R3 = lo(r['mov4']) / lo(r['rest']) * g, lo(r['mov3']) / lo(r['rest']) * g
    Q0, Q, J = r['rest']['charges']['Q'][0], r['mov4']['charges']['Q'][0], r['mov4']['charges']['J'][0][0]; G = r['rest']['kappa'] / (4 * math.pi)
    return dict(R4=R4, R3=R3, B=R3 - R4, A=R4 + 4 * (R3 - R4), rest_over_G=lo(r['rest']) / G, mov4_over_G=lo(r['mov4']) / G,
                point=g * g * (Q * Q - 4 * J * J) / Q0 ** 2, gap=R4 - g * g * (Q * Q - 4 * J * J) / Q0 ** 2,
                C1=max(max(x['residuals'][-1]) for x in r.values()), C2=max(abs(x['F_grav']['0.01'][0] / lo(x) - 1) for x in r.values()))
out = {}
F = trio(d_of(0.0025, 'F'), 0.15, 13.2); out['forecast'] = dict(measured=F, frozen=dict(R4=1.004659, R3=1.045429, gap=-0.002109))
grid = {h: {G: trio(d_of(G), h) for G in GS} for h in HS}
out['grid'] = {f'{h:g}': {f'{G:g}': v for G, v in row.items()} for h, row in grid.items()}
G_ = np.array(GS); per = {}
for h in HS:
    row = {}
    for lab in ('R4', 'R3', 'B', 'A'):
        y = np.array([grid[h][G][lab] for G in GS]); l1 = np.polyfit(G_, y, 1); l2 = np.polyfit(G_, y, 2)
        row[lab] = dict(G0_linear=float(l1[1]), slope=float(l1[0]), G0_quadratic=float(l2[2]), curvature=float(l2[0]), max_resid_linear=float(abs(y - np.polyval(l1, G_)).max()))
    row['lam_star_G0'] = 4 + (row['R4']['G0_linear'] - 1) / abs(row['R4']['G0_linear'] - row['R3']['G0_linear']); per[f'{h:g}'] = row
out['per_h'] = per
H = np.array([h for h in HS for G in GS]); GG = np.array([G for h in HS for G in GS]); X = np.vstack([np.ones(12), H ** 2, GG, GG * H ** 2]).T
joint = {}
for lab in ('R4', 'R3'):
    y = np.array([grid[h][G][lab] for h in HS for G in GS]); c = np.linalg.lstsq(X, y, rcond=None)[0]
    joint[lab] = dict(R00=float(c[0]), a_h2=float(c[1]), b_G=float(c[2]), c_Gh2=float(c[3]), max_resid=float(abs(y - X @ c).max()))
joint['lam_star_00'] = 4 + (joint['R4']['R00'] - 1) / abs(joint['R4']['R00'] - joint['R3']['R00']); out['joint'] = joint
s = {j: json.loads((d_of(0.0025) / f'h0.15_d9.6_L12_{j}.json').read_text()) for j in ('s_rest', 's_mov4')}
out['single'] = {j: lo(s['s_' + j]) / lo(json.loads((d_of(0.0025) / f'h0.15_d9.6_L12_{j}.json').read_text())) for j in ('rest', 'mov4')}
fz = out['forecast']; Bs = [grid[h][G]['B'] for h in HS for G in GS]; sl = [per[f'{h:g}']['R4']['slope'] for h in HS]
out['P'] = dict(
    P1=dict(value=fz['measured']['R4'], pred='1.004659 +- 0.0005', pass_=abs(fz['measured']['R4'] - 1.004659) <= 5e-4),
    P1b=dict(value=fz['measured']['gap'], pred='-0.002109 +- 0.0005', pass_=abs(fz['measured']['gap'] + 0.002109) <= 5e-4),
    P2=dict(value=joint['R4']['R00'], pred='1.000 +- 0.003', pass_=abs(joint['R4']['R00'] - 1) <= 0.003),
    P3=dict(value=joint['lam_star_00'], pred='4.00 +- 0.08', pass_=abs(joint['lam_star_00'] - 4) <= 0.08),
    P4=dict(value=sl, pred='dR4/dG at every h within -0.66 +- 0.15', pass_=all(abs(x + 0.66) <= 0.15 for x in sl)),
    P5=dict(value=[min(Bs), max(Bs)], pred='shift part B = R3 - R4 within 0.040 +- 0.002 at every (h, G)', pass_=all(abs(b - 0.040) <= 0.002 for b in Bs)),
    P6=dict(value=out['single'], pred='single / pair within +-1e-3', pass_=all(abs(v) <= 1e-3 for v in out['single'].values())))
out['P_all'] = {k: v['pass_'] for k, v in out['P'].items()}
(R / 'results/EX-GC81/summary.json').write_text(json.dumps(out, indent=1, default=bool) + '\n'); print(json.dumps(out, indent=1, default=bool))

"""EX-GC80 second path: final-stage R0 from raw F_on - F_off at dt = 0.01 with the antisymmetric pair force, closed-form
h^2 line, and the separation difference. Shared: the records."""
import json, math
from pathlib import Path
O = Path(__file__).resolve().parents[1] / 'results/EX-GC80'; c = math.sqrt(1 - 0.04); fs = json.loads((O / 'final_stage.json').read_text())
def f(d, h, j, dist=9.6, Lm=12):
    r = json.loads((d / f'h{h:g}_d{dist:g}_L{Lm:g}_{j}.json').read_text()); on, off = r['F_on']['0.01'], r['F_off']['0.01']
    return ((on[0] - off[0]) - (on[1] - off[1])) / 2
out = {}
for h in (0.2, 0.15, 0.12, 0.1):
    d = O / f'A_s{fs[f"{h:g}"]}_LF16.2_G0.01'; r0 = f(d, h, 'rest'); out[f'{h:g}'] = dict(R4=f(d, h, 'mov4') / r0 / c, R3=f(d, h, 'mov3') / r0 / c)
x = [h * h for h in (0.2, 0.15, 0.12, 0.1)]; xm = sum(x) / 4
for lab in ('R4', 'R3'):
    y = [out[f'{h:g}'][lab] for h in (0.2, 0.15, 0.12, 0.1)]; ym = sum(y) / 4
    b = sum((a - xm) * (v - ym) for a, v in zip(x, y)) / sum((a - xm) ** 2 for a in x); out[lab + '_inf'] = ym - b * xm
out['lam_star_inf'] = 4 + (out['R4_inf'] - 1) / abs(out['R4_inf'] - out['R3_inf'])
B = O / f'B_s{fs["0.15"]}_LF16.2_G0.01'; sep = {}
for dist in (8.4, 12.0):
    sep[dist] = f(B, 0.15, 'mov4', dist, 13.2) / f(B, 0.15, 'rest', dist, 13.2) / c
out['sep_diff'] = sep[12.0] - sep[8.4]
(O / 'recompute.json').write_text(json.dumps(out, indent=1) + '\n'); print(json.dumps(out, indent=1))

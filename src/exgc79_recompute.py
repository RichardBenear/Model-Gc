"""EX-GC79 second path: R0, lambda* and the h^2 extrapolation rebuilt from raw F_on - F_off at dt = 0.01, using the
antisymmetric pair force (lower - upper)/2 instead of the lower half alone, and a closed-form h^2 line. Shared: the records."""
import json, math
from pathlib import Path
R = Path(__file__).resolve().parents[1] / 'results/EX-GC79'; c = math.sqrt(1 - 0.2 ** 2); out = {}
def f(h, j):
    r = json.loads((R / f'h{h:g}_d9.6_L12_{j}.json').read_text()); on, off = r['F_on']['0.01'], r['F_off']['0.01']
    return ((on[0] - off[0]) - (on[1] - off[1])) / 2
for h in (0.2, 0.15, 0.12, 0.1):
    r0 = f(h, 'rest'); R4, R3 = f(h, 'mov4') / r0 / c, f(h, 'mov3') / r0 / c
    out[f'{h:g}'] = dict(R4=R4, R3=R3, lam_star=4 + (R4 - 1) / abs(R4 - R3))
x = [h * h for h in (0.2, 0.15, 0.12, 0.1)]; xm = sum(x) / 4
for lab in ('R4', 'R3'):
    y = [out[f'{h:g}'][lab] for h in (0.2, 0.15, 0.12, 0.1)]; ym = sum(y) / 4
    b = sum((a - xm) * (v - ym) for a, v in zip(x, y)) / sum((a - xm) ** 2 for a in x); out[lab + '_inf'] = ym - b * xm
out['lam_star_inf'] = 4 + (out['R4_inf'] - 1) / abs(out['R4_inf'] - out['R3_inf'])
(R / 'recompute.json').write_text(json.dumps(out, indent=1) + '\n'); print(json.dumps(out, indent=1))

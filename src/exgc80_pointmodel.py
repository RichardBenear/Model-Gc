"""EX-GC80 post hoc reading: compare measured R0(4) at G = 0.01 and 0.005 (h = 0.15, d = 9.6, box 13.2) with 76's
point model R = gamma^2 (Q^2 - 4 J^2) / Q0^2 built from each run's own in-well charges, and extrapolate both linearly to
G -> 0. Reads only results/EX-GC80 records. Writes results/EX-GC80/pointmodel_reading.json."""
import json, math
from pathlib import Path
O = Path(__file__).resolve().parents[1] / 'results/EX-GC80'; g2 = 1 / (1 - 0.04); out = {}
for G, d in ((0.01, 'B_s2_LF16.2_G0.01'), (0.005, 'C_s2_LF16.2_G0.005')):
    r = {j: json.loads((O / d / f'h0.15_d9.6_L13.2_{j}.json').read_text()) for j in ('rest', 'mov4')}
    Q0 = r['rest']['charges']['Q'][0]; Q = r['mov4']['charges']['Q'][0]; J = r['mov4']['charges']['J'][0][0]
    meas = r['mov4']['F_grav']['0.005'][0] / r['rest']['F_grav']['0.005'][0] * math.sqrt(g2)
    out[f'G{G:g}'] = dict(Q0=Q0, Q=Q, J=J, R4_measured=meas, R4_point=g2 * (Q * Q - 4 * J * J) / Q0 ** 2)
    out[f'G{G:g}']['gap'] = out[f'G{G:g}']['R4_measured'] - out[f'G{G:g}']['R4_point']
a, b = out['G0.01'], out['G0.005']
lin = lambda k: 2 * b[k] - a[k]                      # straight line in G through G = 0.01 and 0.005, evaluated at 0
out['G0_linear'] = dict(R4_measured=lin('R4_measured'), R4_point=lin('R4_point'), gap=lin('gap'),
                        Q0=lin('Q0'), Q=lin('Q'), J=lin('J'))
(O / 'pointmodel_reading.json').write_text(json.dumps(out, indent=1) + '\n'); print(json.dumps(out, indent=1))

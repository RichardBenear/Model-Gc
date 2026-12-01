"""EX-GC78 second path: rebuild R(4), R(3), lambda* and the h^2 ratio from the raw F_on / F_off of each record with the
dt = 0.01 estimate (the summary uses dt = 0.005) and a least-squares line in lambda. Shared: the records."""
import json, math
from pathlib import Path
import numpy as np
R = Path(__file__).resolve().parents[1] / 'results/EX-GC78'; out = {}
for h in ('0.2', '0.15'):
    try:
        r = {j: json.loads((R / f'h{h}_{j}.json').read_text()) for j in ('rest', 'mov4', 'mov3')}
    except FileNotFoundError:
        continue
    f = {j: r[j]['F_on']['0.01'] - r[j]['F_off']['0.01'] for j in r}
    lam = np.array([4.0, 3.0]); y = np.array([f['mov4'], f['mov3']]) / f['rest'] / math.sqrt(1 - 0.2 ** 2)
    b, a = np.linalg.lstsq(np.vstack([lam, np.ones(2)]).T, y, rcond=None)[0]
    out[f'h{h}'] = dict(R4=float(4 * b + a), R3=float(3 * b + a), lam_star=float((1 - a) / b))
if len(out) == 2:
    out['h2_ratio'] = (out['h0.15']['R4'] - 1) / (out['h0.2']['R4'] - 1)
(R / 'recompute.json').write_text(json.dumps(out, indent=1) + '\n'); print(json.dumps(out, indent=1))

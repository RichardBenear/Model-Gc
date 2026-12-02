"""EX-GC82 C5: separate recomputation of P3-P7 from the saved time series (own differencing and windows, no summary code).
Shared dependencies: the run records (kernel totals per readout)."""
import json
from pathlib import Path
ROOT = Path(__file__).resolve().parents[1]; OUT = ROOT / 'results/EX-GC82'
R = {s: json.loads((OUT / f'run_h0.2_L9.6_{s}_T12.json').read_text())['rows'] for s in 'cdr'}
res = {}
c0, d0, r0 = R['c'][0], R['d'][0], R['r'][0]
res['P3_dQ0'] = c0['q'] - d0['q']; res['P3_pred'] = 2 * (c0['e4'] - d0['e4'])
for s, rows in R.items():
    E = rows[0]['H']; n = len(rows); drift = 0.0
    rho0 = None
    for i in range(1, n - 1):
        dD = (rows[i + 1]['D'] - rows[i - 1]['D']) / (rows[i + 1]['t'] - rows[i - 1]['t'])
        rho = rows[i]['q'] - rows[i]['H'] - dD
        if rho0 is None:
            dD0 = (rows[1]['D'] - rows[0]['D']) / (rows[1]['t'] - rows[0]['t'])
            rho0 = rows[0]['q'] - E - dD0
        drift = max(drift, abs(rho - rho0) / E)
    ws = [x for x in rows if x['t'] >= 6 and (x['H'] - x['H_in']) > 0.01 * E]
    rad = sum((x['q'] - x['q_in']) / (x['H'] - x['H_in']) for x in ws) / len(ws) if ws else None
    win = [x for x in rows if 4 <= x['t'] <= 12]
    res[s] = dict(rho_drift=drift, rad_weight=rad, Qin_over_Ein=sum(x['q_in'] for x in win) / sum(x['H_in'] for x in win))
wc = [x for x in R['c'] if 4 <= x['t'] <= 12]; wd = [x for x in R['d'] if 4 <= x['t'] <= 12]
res['P6_ratio'] = (sum(a['q_in'] - b['q_in'] for a, b in zip(wc, wd)) / len(wc)) / res['P3_dQ0']
res['P7'] = {s: res[s]['Qin_over_Ein'] - r0['q'] / r0['H'] for s in 'cd'}
(OUT / 'recompute.json').write_text(json.dumps(res, indent=1) + '\n'); print(json.dumps(res, indent=1))

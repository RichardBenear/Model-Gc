"""EX-GC95 recompute through a separate path: raw measurement records -> ratios, slope, direction match; forecasts checked
against the continuum monopole kappa Q_kappa^2/(4 pi d^2) (no lattice Green function). Shared with the main path: the
measurement records and the calibrated Q_kappa. Our construction; not LaViolette's Model G and not Chain Theory."""
import json, math
from pathlib import Path
R = Path(__file__).resolve().parents[1]; raw = R / 'results/EX-GC95/records'; cal = json.loads((R / 'results/EX-GC95/EX-GC95_calibration.json').read_text())
kap = 4 * math.pi * 0.01; out = {}
for tag, f in cal['forecasts'].items():
    m = json.loads((raw / f'{tag}.json').read_text()); on, off = m['raw']['on_0.005'], m['raw']['off_0.005']
    Qk = cal['S1a'][str(f['h'])]['Q_kappa_%s' % f['kappa_factor']]; Fc = kap * f['kappa_factor'] * Qk ** 2 / (4 * math.pi * f['d'] ** 2)
    out[tag] = dict(F_grav=on - off, ratio_pred=(on - off) / f['F_pred'], pred_vs_continuum=f['F_pred'] / Fc - 1, meas_vs_continuum=(on - off) / Fc)
    print('%-10s %.6e  meas/pred %.5f  pred/continuum-1 %+.1e' % (tag, on - off, out[tag]['ratio_pred'], out[tag]['pred_vs_continuum']))
ax = sorted([(cal['forecasts'][t]['d'], out[t]['F_grav']) for t in out if t.startswith('ax') and '_' not in t])
n = len(ax); lx = [math.log(d) for d, _ in ax]; ly = [math.log(F) for _, F in ax]; mx = sum(lx) / n; my = sum(ly) / n
slope = sum((a - mx) * (b - my) for a, b in zip(lx, ly)) / sum((a - mx) ** 2 for a in lx); print('axis slope', slope)
(R / 'results/EX-GC95/EX-GC95_recompute.json').write_text(json.dumps(dict(rows=out, axis_slope=slope), indent=1) + '\n')

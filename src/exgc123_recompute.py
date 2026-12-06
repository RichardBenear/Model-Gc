"""EX-GC123 separate recomputation: rebuilds Q_p/Q_a, the forecast, the measured pulls and the scores from the raw rates
in the records, with plain json + numpy (no model code). Shared dependency: the raw rates and F_aa themselves."""
import json, sys
from pathlib import Path
import numpy as np
D = Path(__file__).resolve().parents[1] / 'results/EX-GC123'
s0 = json.loads((D / 'records/stage0_h0.12.json').read_text()); F = s0['F']
Qp = -(F['0.0001_0.005'] - F['-0.0001_0.005']) / 2e-4; rat = Qp / s0['Q_a']
fc = json.loads((D / 'EX-GC123_forecast.json').read_text()); sc = json.loads((D / 'EX-GC123_scored.json').read_text())
out = dict(ratio=rat, ratio_diff=abs(rat - fc['Q_p_over_Q_a'])); Fs = {}
for j in (42, 33):
    r = json.loads((D / f'records/pair_h0.12_j{j}.json').read_text()); raw = r['raw']
    Fl = raw['on_0.005'][0] - raw['off_0.005'][0]; Fu = -(raw['on_0.005'][1] - raw['off_0.005'][1]); Fm = (Fl + Fu) / 2
    E = fc['forecasts'][str(j)]['E']; h = 0.12; Faa = (8 * (E[3] - E[1]) - (E[4] - E[0])) / (12 * h)
    x = Fm / (rat * Faa); Fs[j] = (r['d'], Fm)
    out[str(j)] = dict(F_over_pred=x, F_over_aa=Fm / Faa, pass_=abs(x - 1) <= 0.0075, act_miss=abs(Fm / Faa - 1) > 0.0075,
                       diff_vs_scored=abs(x - sc['rows'][str(j)]['F_over_pred']))
(d1, f1), (d2, f2) = Fs[42], Fs[33]; out['slope'] = float(np.log(f1 / f2) / np.log(d1 / d2))
ok = out['ratio_diff'] < 1e-12 and all(out[k]['diff_vs_scored'] < 1e-12 for k in ('42', '33'))
out['agrees_with_scored'] = ok; (D / 'EX-GC123_recompute.json').write_text(json.dumps(out, indent=1, default=float) + '\n')
print(json.dumps(out, indent=1, default=float)); sys.exit(0 if ok else 1)

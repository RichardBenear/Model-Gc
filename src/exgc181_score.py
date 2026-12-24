"""EX-GC181 scorer: applies the forecasts frozen in the explore/LOG.md row (commit 6e54dfb4) unchanged.
python src/exgc181_score.py -> results/EX-GC181/EX-GC181_score.json"""
import json
from pathlib import Path
import numpy as np
r = json.loads(Path('results/EX-GC181/EX-GC181_results.json').read_text()); out = dict(random={}, grid={})
Rs = sorted({v['R'] for v in r['random'].values()})
for R in Rs:
    S = {k: np.array([v['S'][k] for v in r['random'].values() if v['R'] == R]) for k in ('100', '110', '111')}
    A = np.pi * R * R; n = len(S['100'])
    d = {k: (float((S[k] - S['100']).mean()), float((S[k] - S['100']).std(ddof=1) / np.sqrt(n))) for k in ('110', '111')}
    allS = np.concatenate([S[k] for k in S]) / A
    out['random'][str(R)] = dict(n=n, S_over_A_mean={k: float(S[k].mean() / A) for k in S}, sd_S_over_A_100=float(S['100'].std(ddof=1) / A),
                                 diff_vs_100=d, F1=all(abs(m) <= 2 * se for m, se in d.values()))
for R, v in r['grid'].items():
    S = v['S']; out['grid'][R] = dict(S_over_A={k: S[k] / (np.pi * int(R) ** 2) for k in S}, aniso_111=S['111'] / S['100'] - 1, aniso_110=S['110'] / S['100'] - 1)
ratio = out['random'][str(Rs[-1])]['sd_S_over_A_100'] / out['random'][str(Rs[0])]['sd_S_over_A_100']
out['F1'] = all(v['F1'] for v in out['random'].values())
out['F2'] = dict(ratio_sd_R12_R8=ratio, pass_=0.4 <= ratio <= 0.9)
out['F3'] = all(abs(v['aniso_111']) > 0.02 for v in out['grid'].values())
def fit(Rv, y):  # S/(pi R^2) = eta + 2c/R
    B = np.c_[np.ones(len(Rv)), 2 / np.array(Rv, float)]; return np.linalg.lstsq(B, np.array(y), rcond=None)[0].tolist()
out['F4_eta_fit'] = dict(random={k: fit(Rs, [out['random'][str(R)]['S_over_A_mean'][k] for R in Rs]) for k in ('100', '110', '111')},
                         grid={k: fit([int(R) for R in r['grid']], [out['grid'][R]['S_over_A'][k] for R in r['grid']]) for k in ('100', '110', '111')})
out['cpu_core_h'] = r['cpu_s'] / 3600
Path('results/EX-GC181/EX-GC181_score.json').write_text(json.dumps(out, indent=1) + '\n'); print(json.dumps(out, indent=1))

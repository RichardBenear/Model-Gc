"""EX-GC148 scorer (frozen with spec/EX-GC148_plan.md before the run).  CVM, our construction."""
import json, glob
from pathlib import Path
import numpy as np
ROOT = Path(__file__).resolve().parents[1]; OUT = ROOT / 'results/EX-GC148'
D_TURN, D_NOEH, SE_MAX = -0.730, 0.767, 0.30


def main():
    R = [json.loads(Path(p).read_text()) for p in sorted(glob.glob(str(OUT / 'records/D_L12_*_p1.json')))]
    D = np.array([r['out']['D'] for r in R]); n = len(D); m = float(D.mean()); se = float(D.std(ddof=1) / np.sqrt(n)) if n > 1 else float('nan')
    if se > SE_MAX or n < 2: rule = 'inconclusive (SE > 0.3)'
    elif m <= -3 * se: rule = 'T1 turnover: EH-sign long-wave term present; propose box 16'
    elif m >= 3 * se: rule = ('T2 no turnover, but bending below the no-EH picture: box 16 worth proposing' if m <= D_NOEH - 3 * se
                              else 'T2 no turnover down to k a 0.52: recommend stopping the line')
    else: rule = 'T3 flat: box 16 needed to decide'
    res = dict(n=n, D=D.tolist(), D_mean=m, D_se=se, D_sd=float(D.std(ddof=1)) if n > 1 else None, forecast_turnover=D_TURN, forecast_noEH=D_NOEH,
               rule=rule, Pi_mean={c: float(np.mean([r['out']['Pi'][c] for r in R])) for c in ('cos1', 'sin1', 'cos2', 'sin2')},
               cpu_h=[r['cpu_s'] / 3600 for r in R], peak_mb=[r.get('peak_mb') for r in R], platform=[r['meta'] for r in R][:1])
    (OUT / 'scores.json').write_text(json.dumps(res, indent=1) + '\n'); print(json.dumps(res, indent=1))


if __name__ == '__main__': main()

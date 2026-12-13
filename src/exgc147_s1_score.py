"""EX-GC147 Stage 1 scorer (frozen with spec/EX-GC147_stage1_plan.md before the run).  CVM, our construction."""
import json, glob
from pathlib import Path
import numpy as np
ROOT = Path(__file__).resolve().parents[1]; S1 = ROOT / 'results/EX-GC147/stage1'
D_EH = -2 * 7.9e-5 * 8 ** 4 * (4 - 1) * (2 * np.pi / 8) ** 2        # = -1.198: 2 (Pi_EH(k2) - Pi_EH(k1)), heat-kernel G


def main():
    R = [json.loads(Path(p).read_text()) for p in sorted(glob.glob(str(S1 / 'records/D_L8_*.json')))]; ok = [r for r in R if not r.get('error')]
    per = []
    for r in ok:
        reps = r['out']['reps']; per.append({k: float(np.mean([q[k] for q in reps])) for k in ('D', 'P1', 'P2', 'cos1', 'sin1', 'cos2', 'sin2', 'uni')}
                                            | dict(D_probe_se=float(np.std([q['D'] for q in reps], ddof=1) / np.sqrt(len(reps)))))
    D = np.array([p['D'] for p in per]); n = len(D); mean = float(D.mean()); se = float(D.std(ddof=1) / np.sqrt(n))
    res = dict(n=n, failed=len(R) - n, D_mean=mean, D_se=se, D_sd=float(D.std(ddof=1)), D_EH=float(D_EH), ratio=mean / D_EH,
               ratio_se=se / abs(D_EH), P1_mean=float(np.mean([p['P1'] for p in per])), P2_mean=float(np.mean([p['P2'] for p in per])),
               P1_sd=float(np.std([p['P1'] for p in per], ddof=1)), probe_se_mean=float(np.mean([p['D_probe_se'] for p in per])),
               cpu_s_mean=float(np.mean([r['cpu_s'] for r in ok])), per_sample=per)
    res['S1_signal'] = 'PASS' if mean < 0 and abs(mean) >= 3 * se else 'FAIL'
    res['S2_EH_size'] = 'PASS' if 0.3 <= mean / D_EH <= 1.5 else 'FAIL'
    res['decision'] = ('signal seen: propose Stage 2 with the measured signal' if res['S1_signal'] == 'PASS' else
                       ('signal absent at EH scale (|D| < 3 SE with SE <= 0.15): recommend stopping' if se <= 0.15 else 'inconclusive (SE > 0.15)'))
    (S1 / 'stage1_scores.json').write_text(json.dumps(res, indent=1) + '\n'); print(json.dumps({k: v for k, v in res.items() if k != 'per_sample'}, indent=1))


if __name__ == '__main__': main()

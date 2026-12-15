"""EX-GC149 scorer (frozen with spec/EX-GC149_plan.md).  CVM, our construction."""
import json, glob
from pathlib import Path
import numpy as np
ROOT = Path(__file__).resolve().parents[1]; OUT = ROOT / 'results/EX-GC149'
D147 = json.loads((ROOT / 'results/EX-GC147/stage1/stage1_scores.json').read_text())


def ms(x): x = np.asarray(x, float); return float(x.mean()), float(x.std(ddof=1) / np.sqrt(len(x))) if len(x) > 1 else float('nan')


def main():
    R = {t: [json.loads(Path(p).read_text()) for p in sorted(glob.glob(str(OUT / f'records/D_L8_{t}_s*_p1.json')))] for t in ('P', 'H060', 'H085')}
    res = {t: dict(n=len(R[t]), D=[r['out']['D'] for r in R[t]], frac_q_lt_0p03=float(np.mean([r['out']['quality']['frac_q_lt_0p03'] for r in R[t]])) if R[t] else None,
                   cpu_h=float(sum(r['cpu_s'] for r in R[t]) / 3600)) for t in R}
    for t in R:
        if R[t]: res[t]['mean'], res[t]['se'] = ms(res[t]['D'])
    m147, s147 = D147['D_mean'], D147['D_se']; mp, sp = res['P']['mean'], res['P']['se']
    if abs(mp - m147) <= 3 * np.hypot(sp, s147):
        allP = [p['D'] for p in D147['per_sample']] + res['P']['D']; mP, sP = ms(allP); res['P_all'] = dict(pooled=True, mean=mP, se=sP, n=len(allP))
    else: mP, sP = mp, sp; res['P_all'] = dict(pooled=False, mean=mP, se=sP, n=res['P']['n'])
    mH, sH = res['H085']['mean'], res['H085']['se']
    res['R1_clumping_matters'] = 'PASS' if abs(mH - mP) >= 3 * np.hypot(sH, sP) else 'FAIL'
    res['R2_sign_restored'] = 'PASS' if mH <= -3 * sH else 'FAIL'
    res['decision'] = ('sign restored: propose box 12 on hard-core points' if res['R2_sign_restored'] == 'PASS' else
                       'clumping contributes, does not explain the sign; hopping rule next' if res['R1_clumping_matters'] == 'PASS' else
                       ('clumping not the cause (SE <= 0.15); hopping rule next' if sH <= 0.15 else 'inconclusive (SE > 0.15)'))
    (OUT / 'scores.json').write_text(json.dumps(res, indent=1) + '\n'); print(json.dumps(res, indent=1))


if __name__ == '__main__': main()

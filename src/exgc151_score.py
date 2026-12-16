"""EX-GC151 scorer (frozen with spec/EX-GC151_plan.md before the run).  CVM, our construction."""
import json, glob
from pathlib import Path
import numpy as np
ROOT = Path(__file__).resolve().parents[1]; OUT = ROOT / 'results/EX-GC151'


def ms(x): x = np.asarray(x, float); return float(x.mean()), float(x.std(ddof=1) / np.sqrt(len(x)))


def load(tag): return [json.loads(Path(p).read_text())['out'] for p in sorted(glob.glob(str(OUT / f'records/L8_{tag}_s*.json')))]


def main():
    P, H, R = load('P'), load('H085'), load('R')
    uP, sP = ms([o['Pi']['uni'] for o in P]); uH, sH = ms([o['Pi']['uni'] for o in H]); uR, sR = ms([o['Pi']['uni'] for o in R])
    dR, sdR = ms([o['D'] for o in R]); off = ms([o['Pi']['cos1'] + o['Pi']['sin1'] - o['Pi']['uni'] for o in R])
    res = dict(uni=dict(P=[uP, sP], H085=[uH, sH], R=[uR, sR]), D_R=[dR, sdR], P1_R=list(off),
               n=dict(P=len(P), H085=len(H), R=len(R)), sliver_R=float(np.mean([o['quality']['frac_q_lt_0p03'] for o in R])),
               cpu_h=float(sum(json.loads(l)['cpu_s'] for l in (OUT / 'ledger.jsonl').read_text().splitlines()) / 3600))
    dH, sdH = uH - uP, float(np.hypot(sH, sP)); dRu, sdRu = uR - uP, float(np.hypot(sR, sP))
    res['mass_H085'] = [dH, sdH]; res['mass_R'] = [dRu, sdRu]
    res['G1_mass_on_fixed_spread_points'] = 'PASS' if dH >= 3 * sdH else 'FAIL'
    res['G2_no_mass_on_relaxed_points'] = 'PASS' if abs(dRu) < 3 * sdRu and abs(dRu) < 0.1 * abs(dH) else 'FAIL'
    res['G3_EH_sign_on_relaxed_points'] = 'PASS' if dR <= -3 * sdR else 'FAIL'
    g2, g3 = res['G2_no_mass_on_relaxed_points'] == 'PASS', res['G3_EH_sign_on_relaxed_points'] == 'PASS'
    res['decision'] = ('EH sign is a property of even, shape-free substrates: propose box 12 on relaxed points' if g2 and g3 else
                       'EH sign came with the built-in shape: even, shape-free points do not restore it' if g2 and dR >= 3 * sdR else
                       'relaxed points still carry a shape: report' if not g2 else 'inconclusive')
    (OUT / 'scores.json').write_text(json.dumps(res, indent=1) + '\n'); print(json.dumps(res, indent=1))


if __name__ == '__main__': main()

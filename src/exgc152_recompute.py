"""EX-GC152 recompute: rebuild the ladder from the per-mass values by an explicit mass table (no exgc152_run.rung),
compare with scores.json.  CVM, our construction."""
import json, glob
from pathlib import Path
import numpy as np
ROOT = Path(__file__).resolve().parents[1]; OUT = ROOT / 'results/EX-GC152'
MASSES = [0.075, 0.15, 0.225, 0.3, 0.45, 0.6, 0.9, 1.2, 1.8, 2.4]
# masses s x (0.3, 0.6, 0.9, 1.2) as indices into MASSES, weights (1, -2, 9/7, -2/7)
LAD = {0.25: [(0, 1), (1, -2), (2, 9 / 7), (3, -2 / 7)], 0.5: [(1, 1), (3, -2), (4, 9 / 7), (5, -2 / 7)],
       1.0: [(3, 1), (5, -2), (6, 9 / 7), (7, -2 / 7)], 2.0: [(5, 1), (7, -2), (8, 9 / 7), (9, -2 / 7)]}


def main():
    S = json.loads((OUT / 'scores.json').read_text()); out = {}
    for t in ('P', 'H085'):
        fs = sorted(glob.glob(str(OUT / f'records/D_L8_{t}_s*_p1.json'))); out[t] = {}
        for s, lad in LAD.items():
            v = []
            for f in fs:
                ch = json.loads(Path(f).read_text())['out']['ch']; pv = lambda c: sum(w * ch[c]['flav'][i] for i, w in lad)
                v.append(pv('cos2') + pv('sin2') - pv('cos1') - pv('sin1'))
            out[t][str(s)] = dict(mean=float(np.mean(v)), diff=float(np.mean(v) - S[t][str(s)]['mean']))
    (OUT / 'recompute.json').write_text(json.dumps(out, indent=1) + '\n'); print(json.dumps(out, indent=1))


if __name__ == '__main__': main()

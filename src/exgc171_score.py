"""EX-GC171 Stage A scorer (frozen forecasts; spec/EX-GC171_plan.md, frozen section). Separate loop over the raw
record. -> results/EX-GC171/exgc171_score.json"""
import json
from pathlib import Path
import numpy as np
D = Path(__file__).resolve().parents[1] / 'results/EX-GC171'
d = json.loads((D / 'exgc171_A.json').read_text())
S = {}
S['G1'] = dict(value=d['G1'], pass_=d['G1'] <= 1e-12)
S['A1-F1'] = dict(value=d['A1_maxdev'], pass_=d['A1_maxdev'] <= 1e-12)
a2 = max(abs(a['smin'] - a['exact']) for a in d['A2'])
S['A2-F2'] = dict(value=a2, pass_=a2 <= 1e-10)
ii = [r for r in d['A3'] if r['reading'] == 'ii']
dev = max(r['closed_dev'] for r in ii); an = max(r['aniso_in_out'] for r in ii)
S['A3-F3'] = dict(closed_dev=dev, aniso=an, pass_=dev <= 1e-10 and an <= 1e-6)
i_ = {r['n']: r['aniso_in_out'] for r in d['A3'] if r['reading'] == 'i'}
S['A3-F3b'] = dict(aniso=i_, pass_=i_[4] > 0.01 and i_[8] > 0.01 and i_[16] < 0.01 and i_[24] < 0.01)
f4 = []
for a in d['A4']:
    if a['r'] != 1:
        continue
    V = {int(k): v for k, v in a['V'].items()}
    f4.append(dict(n=a['n'], reading=a['reading'], ok=V[2] < V[1] and V[3] < V[0], d=[V[w] - V[0] for w in range(4)]))
S['A4-F4'] = dict(rows=f4, pass_=all(r['ok'] for r in f4))
a5 = [r for r in d['A5'] if r['ring_weight_power'] == 1]
S['A5-F5'] = dict(W={r['n']: r['W'] for r in a5}, pass_=all(abs(r['W'] - 1) <= 0.01 for r in a5))
g2 = max(v for r in d['G2'].values() for v in r['rel'].values())
S['G2'] = dict(value=g2, pass_=g2 <= 0.02)
g3 = max(r['matrix_smin_at_pole'] for r in d['A5'])
S['G3-pole'] = dict(value=g3, pass_=g3 <= 1e-8)
(D / 'exgc171_score.json').write_text(json.dumps(S, indent=1, default=float))
for k, v in S.items():
    print(k, v['pass_'], {a: b for a, b in v.items() if a not in ('pass_', 'rows')})

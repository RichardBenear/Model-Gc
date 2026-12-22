"""EX-GC171 Stage A2 scorer (frozen R1-R4, gate GA). -> results/EX-GC171/exgc171_A2_score.json"""
import json
from pathlib import Path
import numpy as np
D = Path(__file__).resolve().parents[1] / 'results/EX-GC171'
d = json.loads((D / 'exgc171_A2.json').read_text()); S = {}
S['R1'] = dict(dev=max(r['closed_dev'] for r in d['R1']), aniso=max(r['aniso'] for r in d['R1']))
S['R1']['pass_'] = S['R1']['dev'] <= 1e-10 and S['R1']['aniso'] <= 1e-6
S['GA'] = dict(max_rel=max(r['rel'] for r in d['R2'])); S['GA']['pass_'] = S['GA']['max_rel'] <= 0.01
S['R2'] = dict(pass_=all(r['dV48'] < 0 for r in d['R2']) and S['GA']['pass_'])
r3 = [(row['n'], row['L']['12']['d1'], row['L']['12']['d3']) for row in d['R3R4']]
S['R3'] = dict(rows=r3, pass_=all(abs(a - b) <= 1e-10 and a > 0 for _, a, b in r3))
r4 = []
for row in d['R3R4']:
    v = [row['L'][L]['d2'] for L in ('12', '16', '20')]; c = row['closed48_r1']
    dist = [abs(x - c) for x in v]
    r4.append(dict(n=row['n'], values=v, closed=c, monotone=dist[0] > dist[1] > dist[2], L20_rel=dist[2] / abs(c)))
S['R4'] = dict(rows=r4, pass_=all(r['monotone'] and r['L20_rel'] <= 0.5 for r in r4))
dv = {r['n']: -r['dV48'] for r in d['R2'] if r['r'] == 1}
ns = np.array(sorted(dv)); S['scaling_slope_r1_n8_24'] = float(np.polyfit(np.log(ns[1:]), np.log([dv[n] for n in ns[1:]]), 1)[0])
(D / 'exgc171_A2_score.json').write_text(json.dumps(S, indent=1, default=float))
for k, v in S.items():
    print(k, v)

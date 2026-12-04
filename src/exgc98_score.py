"""EX-GC98 scoring (plan A1, B1-B3) -> results/EX-GC98/EX-GC98_results.json. Our construction; not LaViolette's Model G."""
import json
from pathlib import Path
ROOT = Path(__file__).resolve().parents[1]; OUT = ROOT / 'results/EX-GC98'; REC = OUT / 'records'
R = {p.stem: json.loads(p.read_text()) for p in REC.glob('*.json')}
A = json.loads((OUT / 'EX-GC98_stageA.json').read_text())
want = {'C': '2', 'R1': '3', 'R2': '2'}
A1 = A['covariant']['speed2'] == 'N**4' and all(A[D][r]['speed_exponent'] == want[r] for D in ('d=2', 'd=3') for r in want) and \
     A['d=3']['R2']['w_E'] == A['d=3']['C']['w_E'] and A['d=3']['R2']['w_B'] == A['d=3']['C']['w_B']
bend = {k: v for k, v in R.items() if k.startswith('bend_')}
divmax = max([v[t]['div_end'] for v in bend.values() for t in ('well', 'flat')] + [v[n]['div_end'] for k, v in R.items() if k.startswith('speed_') for n in ('1.01', '0.99')])
hconv = {f'{r}_b{b:g}': abs(R[f'bend_h0.125_{r}_b{b:g}']['angle'] / R[f'bend_h0.25_{r}_b{b:g}']['angle'] - 1) for r in want for b in (6, 8, 10)}
B1 = dict(flat_energy=max(R[f'flat_h{h:g}']['energy_rel'] for h in (0.25, 0.125)), div=divmax, h_change=hconv)
B1['pass'] = bool(B1['flat_energy'] <= 1e-6 and divmax <= 1e-12 and max(hconv.values()) <= 0.05)
B2 = {r: dict(k_h025=R[f'speed_h0.25_{r}']['k'], k_h0125=R[f'speed_h0.125_{r}']['k']) for r in want}
for r in want: B2[r]['pass'] = abs(B2[r]['k_h0125'] - int(want[r])) <= 0.05
B3 = {}
for r in want:
    tol = 0.15 if r == 'R1' else 0.1
    rows = {f'b{b:g}': dict(ratio_h0125=R[f'bend_h0.125_{r}_b{b:g}']['ratio'], ratio_h025=R[f'bend_h0.25_{r}_b{b:g}']['ratio']) for b in (6, 8, 10)}
    B3[r] = dict(rows=rows, pass_=all(abs(x['ratio_h0125'] - int(want[r])) <= tol for x in rows.values()))
cpu = sum(v.get('cpu_s', 0) for v in R.values()) / 3600
out = dict(A1=A1, B1=B1, B2=B2, B2_pass=all(v['pass'] for v in B2.values()), B3=B3, B3_pass=all(v['pass_'] for v in B3.values()), cpu_h=cpu)
(OUT / 'EX-GC98_results.json').write_text(json.dumps(out, indent=1, default=float) + '\n'); print(json.dumps(out, indent=1, default=float))

"""EX-GC99 scoring (plan A1-A2, B1-B3) -> results/EX-GC99/EX-GC99_results.json. Our construction; not LaViolette's Model G."""
import json
from pathlib import Path
ROOT = Path(__file__).resolve().parents[1]; OUT = ROOT / 'results/EX-GC99'; REC = OUT / 'records'
R = {p.stem: json.loads(p.read_text()) for p in REC.glob('*.json')}; A = json.loads((OUT / 'EX-GC99_stageA.json').read_text())
want = {'C': 2.0, 'U': 1.5}; BS = (6, 8, 10)
hconv = {f'{r}_b{b}': abs(R[f'bend_h0.125_{r}_b{b}']['angle'] / R[f'bend_h0.25_{r}_b{b}']['angle'] - 1) for r in want for b in BS}
B1 = dict(flat_energy=max(R[f'flat_h{h:g}']['energy_rel'] for h in (0.25, 0.125)), h_change=hconv)
B1['pass'] = bool(B1['flat_energy'] <= 1e-6 and max(hconv.values()) <= 0.05)
B2 = {r: dict(k_h025=R[f'speed_h0.25_{r}']['k'], k_h0125=R[f'speed_h0.125_{r}']['k']) for r in want}
for r in want: B2[r]['pass'] = abs(B2[r]['k_h0125'] - want[r]) <= 0.05
B3 = {r: dict(rows={f'b{b}': dict(h0125=R[f'bend_h0.125_{r}_b{b}']['ratio'], h025=R[f'bend_h0.25_{r}_b{b}']['ratio']) for b in BS}) for r in want}
for r in want: B3[r]['pass'] = all(abs(v['h0125'] - want[r]) <= 0.1 for v in B3[r]['rows'].values())
UC = {f'b{b}': R[f'bend_h0.125_U_b{b}']['angle'] / R[f'bend_h0.125_C_b{b}']['angle'] for b in BS}
out = dict(A1=A['A1_pass'], A2=A['A2_pass'], B1=B1, B2=B2, B2_pass=all(v['pass'] for v in B2.values()), B3=B3,
           B3_pass=all(v['pass'] for v in B3.values()), U_over_C_h0125=UC, cpu_h=sum(v.get('cpu_s', 0) for v in R.values()) / 3600)
(OUT / 'EX-GC99_results.json').write_text(json.dumps(out, indent=1, default=float) + '\n'); print(json.dumps(out, indent=1, default=float))

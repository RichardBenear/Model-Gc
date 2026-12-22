"""EX-GC165 scorer (plan spec/EX-GC165_plan.md): reads stage0, stage1, recompute JSON."""
import json
from pathlib import Path
import numpy as np
R = Path(__file__).resolve().parents[1] / 'results/EX-GC165'
s0 = json.loads((R / 'exgc165_stage0.json').read_text())
s1 = json.loads((R / 'exgc165_stage1.json').read_text())
rc = json.loads((R / 'exgc165_recompute.json').read_text())
Zpi = {r['n']: r['Z'] for r in s0['rows'] if abs(r['theta'] - np.pi) < 1e-12}
F1 = all(z > 0 for z in Zpi.values())
F2 = {}
for n in (4, 8, 16, 32):
    z = [r['Z'] for r in sorted([r for r in s0['rows'] if r['n'] == n], key=lambda r: -r['theta'])]
    F2[n] = all(b > a for a, b in zip(z, z[1:]))
bound = [r for r in s1['rows'] if r['E'] < r['N'] * r['m_inf'] * (1 - 1e-3)]
F3 = any(r['N'] == 8 for r in bound)
F5 = all(r['R'] >= 2 and r['w'] >= 1 for r in bound)
G1 = all(g['rel'] <= 1e-5 for g in rc['G1'])
G2 = all(abs(g['Z_hi'] / g['Z_main'] - 1) <= 1e-3 for g in s0['G2'])
score = dict(S0_F1=F1, Z_pi=Zpi, S0_F2=all(F2.values()), S0_F2_by_n=F2, S1_F3=F3,
             S1_F4='not testable (one bound N per ring)', S1_F5=F5,
             bound=[{k: r[k] for k in ('n', 'N', 'binding', 'R', 'w', 'theta_in')} for r in bound],
             G1=G1, G1_pass_points=sum(g['rel'] <= 1e-5 for g in rc['G1']), G1_points=len(rc['G1']),
             G2=G2, G2_rel=[abs(g['Z_hi'] / g['Z_main'] - 1) for g in s0['G2']],
             G3=rc['G3_max_rel'] <= 1e-10, G4=all(g['rel'] <= 1e-3 for g in rc['G4']))
(R / 'exgc165_score.json').write_text(json.dumps(score, indent=1, default=float))
print(json.dumps(score, indent=1, default=float))

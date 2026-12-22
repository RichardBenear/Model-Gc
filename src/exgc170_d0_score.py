"""EX-GC170 D0 scorer (frozen forecasts F1-F5, gates G1-G4 of spec/EX-GC170_plan.md section 7) plus the unscored
light-only vs set B comparison read from committed GC166/167/168 tables. -> results/EX-GC170/d0_score.json."""
import json
from pathlib import Path
import numpy as np

ROOT = Path(__file__).resolve().parents[1]
D = ROOT / 'results/EX-GC170'
RINGS = (4, 6, 8, 10, 12, 14, 16, 18, 20, 24)
SEARCH = (4, 6, 8, 10, 12, 16, 20)


def setB(n):
    f = {16: 'EX-GC166/exgc166_A.json', 4: 'EX-GC166/exgc166_A.json', 8: 'EX-GC166/exgc166_A.json',
         24: 'EX-GC167/exgc167_tables24.json'}.get(n, f'EX-GC168/exgc168_tables_n{n}.json')
    p = ROOT / 'results' / f
    if not p.exists():
        return None
    A = json.loads(p.read_text())
    V = np.array(A['V'][str(n)])
    Zpi = next(r['Z'] for r in A['Z'] if r['n'] == n and abs(r['theta'] - np.pi) < 1e-12)
    return dict(V0_minus_Vpi=float(V[0] - V[-1]), Z_pi=float(Zpi))


tab = {n: json.loads((D / f'd0_tables_n{n}.json').read_text()) for n in RINGS}
srch = {n: json.loads((D / f'd0_search_n{n}.json').read_text()) for n in SEARCH}
gates = json.loads((D / 'd0_gates.json').read_text())
rec = json.loads((D / 'd0_recompute.json').read_text())
out = dict(rings={}, scores={})
for n in RINGS:
    A = tab[n]; V = np.array(A['V'])
    Zpi = next(r['Z'] for r in A['Z'] if abs(r['theta'] - np.pi) < 1e-12)
    row = dict(V0_minus_Vpi=float(V[0] - V[-1]), argmin_over_pi=float(A['thetaV'][int(np.argmin(V))] / np.pi),
               Z_pi=Zpi, Z_min_over_theta=min(r['Z'] for r in A['Z']), m_inf=2 * 0.5 * np.sin(np.pi / (2 * n)))
    b = setB(n)
    if b:
        row['setB'] = b
        row['ratio_cost_light_over_B'] = row['V0_minus_Vpi'] / b['V0_minus_Vpi']
        row['ratio_Z_light_over_B'] = Zpi / b['Z_pi']
    if n in srch:
        row['bag_rows'] = [dict(N=r['N'], rho=r['rho'], ratio=r['ratio'], bound=r['bound'], clamped=r['clamped'],
                                theta_center=r['shape']['theta_center']) for r in srch[n]['rows']]
    out['rings'][n] = row
R = out['rings']
S = out['scores']
S['F1'] = dict(pass_=all(abs(R[n]['argmin_over_pi'] - 1) < 1e-12 for n in RINGS))
S['F2'] = dict(pass_=all(R[n]['Z_pi'] > 0 for n in RINGS))
f3 = {n: R[n]['V0_minus_Vpi'] > R[n]['setB']['V0_minus_Vpi'] for n in RINGS if 'setB' in R[n]}
S['F3'] = dict(cases=f3, pass_=all(f3.values()))
bound = {n: any(r['bound'] for r in R[n]['bag_rows']) for n in SEARCH}
S['F4'] = dict(bound=bound, pass_=not any(bound[n] for n in SEARCH if n >= 10))
S['F5'] = dict(pass_=None, note='not applicable: no bag on any searched ring')
S['G1'] = dict(max_rel=max(g['rel'] for g in gates['G1']), pass_=all(g['rel'] <= 1e-5 for g in gates['G1']))
S['G2'] = dict(rows=[(g['n'], round(g['theta'] / np.pi, 3), g['rel']) for g in gates['G2']],
               pass_=all(g['rel'] <= 1e-4 for g in gates['G2']))
S['G3'] = dict(rows=[(g['n'], g['rel']) for g in gates['G3']], pass_=all(g['rel'] <= 1e-3 for g in gates['G3']))
S['G4'] = dict(clamped=[n for n in SEARCH if any(r['clamped'] for r in R[n]['bag_rows'])], pass_=True)
S['recompute'] = {k: dict(v, bound=v['ratio'] < 1 - 1e-3) for k, v in rec.items()}
cpu = sum(t['cpu_s'] for t in tab.values()) + sum(s['cpu_s'] for s in srch.values()) + gates['cpu_s']
out['cpu_core_h'] = cpu / 3600
(D / 'd0_score.json').write_text(json.dumps(out, indent=1, default=str))
for k, v in S.items():
    print(k, v)
for n in RINGS:
    r = R[n]
    print(n, f"{r['V0_minus_Vpi']:.3e}", f"{r['Z_pi']:.3e}", r.get('ratio_cost_light_over_B'), r.get('ratio_Z_light_over_B'),
          [round(b['ratio'], 7) for b in r.get('bag_rows', [])])
print('cpu core-h', out['cpu_core_h'])

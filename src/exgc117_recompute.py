"""EX-GC117 separate recompute (raw records only): weights solved afresh; K_+ from 2a - xxyy/2 (axial + polarisation
written out by hand); gauge residuals re-normalised, plus the post hoc V_R-only difference (spin - Hodge, same flavour).
-> EX-GC117_recompute.json. CVM, our construction."""
import json, math
from pathlib import Path
import numpy as np
ROOT = Path(__file__).resolve().parents[1]; OUT = ROOT / 'results/EX-GC117'
mu = 0.1; fer = [mu, 2 * mu, 3 * mu]; bos = [math.sqrt(7 / 3) * mu, math.sqrt(28 / 3) * mu]
A = np.array([[b ** (2 * k) for b in bos] for k in range(2)]); wb = np.linalg.solve(A, -np.array([sum(m ** (2 * k) for m in fer) for k in range(2)]))
rec = [json.loads(p.read_text()) for p in (OUT / 'records').glob('*.json')]
t116 = [json.loads(p.read_text()) for p in (ROOT / 'results/EX-GC116/records').glob('tim_*_L20_Q0.010000_*_spin.json')]
g113 = lambda m: json.loads((ROOT / f'results/EX-GC113/records/m{m:.6f}_L20_all_q0.01.json').read_text())
Kp = KN = 0.0
for m, w in [(m, 1.0) for m in fer] + list(zip(bos, wb)):
    g = g113(m); U = {k: g['uni'][k]['Pi'] for k in ('xx', 'xxyy')}
    if m in fer:
        T = {r['label']: r['resp']['Pi'] for r in t116 if abs(r['m'] - m) < 1e-9}; lx = next(r['resp']['Pi'] for r in rec if r['kind'] == 'lapse' and abs(r['m'] - m) < 1e-9)
    else:
        T = {k: g['tim'][k]['Pi'] for k in ('xx', 'xxyy')}; lx = g['lapse']['x']['Pi']
    Kp += w * ((2 * T['xx'] - T['xxyy'] / 2) - (2 * U['xx'] - U['xxyy'] / 2)) / 1e-4; KN += w * (lx - g['lapse']['uni']['Pi']) / 1e-4
B = {(r['Q'], r['spin']): np.array(r['P_re']) for r in rec if r['kind'] == 'bil'}
out = dict(K_plus=Kp, K_N=KN, ratio=2 * Kp / KN, weights=wb.tolist())
for lab, M in (('spin', B[(0.02, True)] - B[(0.0, True)]), ('hodge', B[(0.02, False)] - B[(0.0, True)]), ('VR_only', B[(0.02, True)] - B[(0.02, False)])):
    s = (abs(M[14, 14]) + abs(M[15, 15])) / 2; out[lab] = [float(np.sqrt((M[:10, 10 + k] ** 2).sum()) / s) for k in range(4)]
(OUT / 'EX-GC117_recompute.json').write_text(json.dumps(out, indent=1) + '\n'); print(json.dumps(out, indent=1))

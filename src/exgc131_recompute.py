"""EX-GC131 recompute: (1) s = 1, L 20 by the eigenvalue route vs the slogdet record; (2) independent re-sum of the
raw per-flavour records with PV weights re-solved from the masses (STr M^0,2,4 = 0). CVM, our construction."""
import os
for k in ('OMP_NUM_THREADS', 'OPENBLAS_NUM_THREADS', 'MKL_NUM_THREADS'):
    os.environ[k] = '1'
import json, sys
from pathlib import Path
import numpy as np
sys.path.insert(0, str(Path(__file__).resolve().parent))
import exgc131 as G
recs = [json.loads(p.read_text()) for p in (G.OUT / 'records').glob('*.json')]


def wts(ms):
    ms = np.asarray(ms); A = np.array([ms[3:] ** p for p in (0, 2, 4)]); rhs = -np.array([(ms[:3] ** p).sum() for p in (0, 2, 4)])
    return np.r_[np.ones(3), np.linalg.solve(A, rhs)]


out = {}
r1 = next(r for r in recs if abs(r['s'] - 1) < 1e-9 and r['L'] == 20); e = G.KA(1.0, 20, route='eig'); w = wts(r1['masses'])
out['eig_vs_slog_rel'] = {pl: abs(np.dot(w, e[pl]) / np.dot(w, r1['K_A_per_flavour'][pl]) - 1) for pl in ('zx', 'xy')}
res = json.loads((G.OUT / 'EX-GC131_results.json').read_text())
ka = {}
for r in recs:
    w = wts(r['masses'])
    for pl in ('zx', 'xy'): ka[(round(r['s'], 4), r['L'], pl)] = float(np.dot(w, r['K_A_per_flavour'][pl]))
Lmax = {}
for (s, L, pl) in ka: Lmax[s] = max(Lmax.get(s, 0), L)
rho = {(s, pl): ka[(s, Lmax[s], pl)] / G.F0[min(G.F0, key=lambda x: abs(x - s))] for (s, L, pl) in ka}
out['r'] = {f's{s:.4f}_{pl}': rho[(s, pl)] / rho[(1.0, pl)] for (s, pl) in rho}
out['max_abs_diff_r_vs_scorer'] = max(abs(out['r'][k] - res['r'][k]) for k in res['r'])
(G.OUT / 'EX-GC131_recompute.json').write_text(json.dumps(out, indent=1, default=float)); print(json.dumps(out, indent=1, default=float))

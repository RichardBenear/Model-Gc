"""EX-GC104 C1 checks -> results/EX-GC104/checks.json (a-g as the plan and its implementation notes).
Our construction; not LaViolette's Model G and not Chain Theory."""
import json, sys, time
from pathlib import Path
import numpy as np
sys.path.insert(0, str(Path(__file__).resolve().parent))
import exgc104 as X
ROOT = Path(__file__).resolve().parents[1]; OUT = ROOT / 'results/EX-GC104'
t0 = time.process_time(); c = X.checks()
r = X.respA(0.2, 32, np.zeros(3), [X.tolist(X.tt_basis((1, 0, 0), 3)['p'])])
g103 = json.loads((ROOT / 'results/EX-GC103/records/m0.2_L32_j0.json').read_text())
c['C1b'] = dict(Pi=2 * r['Pi'][0][0], kappa=2 * r['kappa_t'][0][0], gc103_Pi=g103['Pi'], gc103_kappa=g103['kappa_t'],
                abs_Pi=abs(2 * r['Pi'][0][0] - g103['Pi']), abs_kappa=abs(2 * r['kappa_t'][0][0] - g103['kappa_t']))
B = X.tt_basis((1, 0, 0), 4); es = [X.tolist(B['p']), X.tolist(B['x'])]
a = np.array(X.respB2(0.2, 8, X.qvec(8, (1, 0, 0), 1, 4), es)['Pi']); q = np.zeros(4); q[3] = 2 * np.pi / 8; b = np.array(X.respB2(0.2, 8, q, es)['Pi'])
c['C1e'] = float(np.abs(a - b).max() / np.abs(a).max())
Bi = X.tt_basis((1, 2, 3), 4); inv = {}
for qq in (np.zeros(4), q):
    Q = {k: X.respB2(0.3, 8, qq, [X.tolist(v)])['Pi'][0][0] for k, v in X.INV.items()}
    d = np.array(X.respB2(0.3, 8, qq, [X.tolist(Bi['p']), X.tolist(Bi['x'])])['Pi'])
    inv[f'q{int(bool(qq.any()))}'] = float(np.abs(d - np.array([[X.from_inv(Q, Bi[u], Bi[v]) for v in 'px'] for u in 'px'])).max())
c['invariant_shortcut'] = inv
recs = [json.loads(p.read_text()) for p in (OUT / 'records').glob('A_*.json')]
c['C1f'] = max(abs(-np.polyfit(np.array(r['omegas']) ** 2, np.array(r['Epp_dyn'])[:, i, i], 2)[1] / r['kappa_t'][i][i] - 1) for r in recs for i in (0, 1))
g = {}
for n in ((1, 0, 0), (1, 1, 0)):
    T = X.tt_basis(n, 3)
    for k in ('p', 'x'):
        ex = X.exact_realspace(3, 0.5, 4, T[k], n, 1); pr = X.respA(0.5, 4, X.qvec(4, n, 1, 3), [X.tolist(T[k])])['Pi'][0][0]; g[f'D3_{n}_{k}'] = abs(ex / pr - 1)
T = X.tt_basis((1, 1, 0), 4); ex = X.exact_realspace(4, 0.5, 4, T['x'], (1, 1, 0), 1); pr = X.respB2(0.5, 4, X.qvec(4, (1, 1, 0), 1, 4), [X.tolist(T['x'])])['Pi'][0][0]
g['D4_110_x'] = abs(ex / pr - 1); c['C1g'] = g
fl = [c[f'D{D}_flatM'] for D in (3, 4)]; he = [c[k] for k in c if 'herm' in k]; fd = [v['rel'] for k, v in c.items() if k.startswith('C1c')]
c['pass'] = bool(max(fl) <= 1e-14 and c['C1b']['abs_Pi'] <= 1e-10 * abs(g103['Pi']) and c['C1b']['abs_kappa'] <= 1e-10 * g103['kappa_t'] and max(fd) <= 1e-6 and max(he) <= 1e-14 and c['C1e'] <= 1e-10 and c['C1f'] <= 1e-4)
c['cpu_s'] = time.process_time() - t0
(OUT / 'checks.json').write_text(json.dumps(c, indent=1, default=str) + '\n'); print(json.dumps(c, indent=1, default=str))

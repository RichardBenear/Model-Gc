"""EX-GC112 separate recompute (shares only raw records with the scorer). Supertrace weights solved afresh; tensor
kernels contracted with Codex's J-formula; q -> 0 limit by least-squares fit K(q) = K0 + b q^2 (+ c q^4 when three or
more momenta) over all available q, instead of Richardson pairs. -> EX-GC112_recompute.json.
Our construction; not LaViolette's Model G and not Chain Theory."""
import json, math, sys
from pathlib import Path
import numpy as np
sys.path.insert(0, str(Path(__file__).resolve().parent))
from exgc104 import tt_basis, DIRS
ROOT = Path(__file__).resolve().parents[1]; OUT = ROOT / 'results/EX-GC112'
rec111 = [json.loads(p.read_text()) for p in (ROOT / 'results/EX-GC111/records').glob('*.json')]
rec = [json.loads(p.read_text()) for p in (OUT / 'records').glob('*.json')]
eq = lambda a, b: abs(a - b) < 1e-9


def J(e):
    e = np.asarray(e); return float(np.sum(np.diag(e) ** 2) / np.sum(e ** 2))


def Kc(X, Y, Z, e):
    j = J(e); return j * (2 * X - Y / 2) + (1 - j) * Z / 2


def raw(m, L, q):
    """(uniform xx, xxyy, xy, lapse), (temporal xx, xxyy, xy), lapse at q."""
    r1 = next((r for r in rec111 if eq(r['m'], m) and r['L'] == L), None)
    if r1: u = [r1['uni'][k]['Pi'] for k in ('xx', 'xxyy', 'xy')] + [r1['lapse']['uni']['Pi']]
    else:
        r = next(r for r in rec if eq(r['m'], m) and r['L'] == L and r['kind'] == 'uni'); u = [r['inv'][k]['Pi'] for k in ('xx', 'xxyy', 'xy')] + [r['lapse']['Pi']]
    if r1 and eq(q, 0.02): t = [r1['tim'][k]['Pi'] for k in ('xx', 'xxyy', 'xy')]; n = r1['lapse']['x']['Pi']
    else:
        t = next(r for r in rec if eq(r['m'], m) and r['L'] == L and eq(r['q'], q) and r['kind'] == 'tim'); t = [t['inv'][k]['Pi'] for k in ('xx', 'xxyy', 'xy')]
        n = next(r for r in rec if eq(r['m'], m) and r['L'] == L and eq(r['q'], q) and r['kind'] == 'lapse')['lapse']['Pi']
    return u, t, n


def bal(mu, L, q):
    ms = (mu, 3 * mu, math.sqrt(5) * mu); W = (1.0, 1.0, -(ms[0] ** 2 + ms[1] ** 2) / ms[2] ** 2)
    X = Y = Z = KN = 0.0
    for m, w in zip(ms, W):
        u, t, n = raw(m, L, q); X += w * (t[0] - u[0]); Y += w * (t[1] - u[1]); Z += w * (t[2] - u[2]); KN += w * (n - u[3])
    B = tt_basis(DIRS['100'], 4); return dict(Kp=Kc(X, Y, Z, B['p']) / q ** 2, Kx=Kc(X, Y, Z, B['x']) / q ** 2, KN=KN / q ** 2)


out = {}
for mu, L, qs in ((0.05, 28, (0.02, 0.005, 0.0025)), (0.05, 24, (0.02, 0.0025)), (0.1, 20, (0.02, 0.01, 0.005))):
    try: sec = {q: bal(mu, L, q) for q in qs}
    except StopIteration: out[f'{mu:g}_L{L}'] = 'incomplete'; continue
    q2 = np.array(qs) ** 2; A = np.vstack([np.ones_like(q2), q2] + ([q2 ** 2] if len(qs) >= 3 else [])).T
    fit = {k: float(np.linalg.lstsq(A, [sec[q][k] for q in qs], rcond=None)[0][0]) for k in ('Kp', 'Kx', 'KN')}
    fit['oneG'] = 2 * fit['Kp'] / fit['KN']; fit['per_mu2'] = {k: fit[k] / mu ** 2 for k in ('Kp', 'Kx', 'KN')}
    out[f'{mu:g}_L{L}'] = dict(secants={f'{q:g}': v for q, v in sec.items()}, q0_fit=fit)
(OUT / 'EX-GC112_recompute.json').write_text(json.dumps(out, indent=1) + '\n'); print(json.dumps({k: (v['q0_fit'] if isinstance(v, dict) else v) for k, v in out.items()}, indent=1))

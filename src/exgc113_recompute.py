"""EX-GC113 separate recompute (shares only raw records with the scorer). Weights solved afresh from
STr M^k = 0 (k = 0, 2, and 4 for C) with a fermion weight +1; uniform and temporal contractions of traceless tensors by
the J-formula J(2X - Y/2) + (1 - J) Z/2 (not exgc104.from_inv); gauge tensors rebuilt here from the vertex-displacement
formula. Gives r0, r2 for the vector modes, K+, Kx, K_N, one G. -> EX-GC113_recompute.json.
Our construction; not LaViolette's Model G and not Chain Theory."""
import json, math
from pathlib import Path
import numpy as np
ROOT = Path(__file__).resolve().parents[1]; OUT = ROOT / 'results/EX-GC113'
REC = [json.loads(p.read_text()) for p in (OUT / 'records').glob('*.json')]
G112 = [json.loads(p.read_text()) for p in (ROOT / 'results/EX-GC112/records').glob('*.json')]
eq = lambda a, b: abs(a - b) < 1e-9; s2 = 1 / math.sqrt(2)
VEC = dict(ax_v=((1, 0, 0, 0), (0, 1, 0, 0)), mix_v1=((s2, 0, 0, s2), (0, 1, 0, 0)), mix_v2=((s2, 0, 0, s2), (s2, 0, 0, -s2)))


def masses(spec, mu):
    if spec == 'A': return [(mu, 1), (3 * mu, 1), (math.sqrt(5) * mu, None)]
    return [(mu, 1), (2 * mu, 1), (3 * mu, 1), (math.sqrt(7 / 3) * mu, None), (math.sqrt(28 / 3) * mu, None)]


def weights(fl):
    """Unknown boson weights from STr M^(2k) = 0, k = 0.. (number of bosons - 1) ... plus STr 1 = 0."""
    fx = [(m, w) for m, w in fl if w is not None]; bs = [m for m, w in fl if w is None]; nb = len(bs)
    A = np.array([[b ** (2 * k) for b in bs] for k in range(nb)]); rhs = -np.array([sum(w * m ** (2 * k) for m, w in fx) for k in range(nb)])
    if nb == 1: A = np.array([[1.0]]); rhs = np.array([-sum(w for m, w in fx)])
    wb = np.linalg.solve(A, rhs); out = list(fx) + list(zip(bs, wb))
    assert all(abs(sum(w * m ** (2 * k) for m, w in out)) < 1e-9 for k in range(nb + 1)), out
    return out


def gt(qh, xi, q):
    k = q * np.array(qh, float); s = 2 * np.sin(k / 2); c = np.cos(k / 2); a = np.array([s[i] * np.prod([c[j] for j in range(4) if j != i]) for i in range(4)])
    xi = np.array(xi, float); e = np.outer(a, xi) + np.outer(xi, a); return e / np.linalg.norm(e)


def Jc(inv, e):
    J = float(np.sum(np.diag(e) ** 2)); return J * (2 * inv[0] - inv[1] / 2) + (1 - J) * inv[2] / 2


def get(m, L, kind, q=0.01):
    for r in REC:
        if eq(r['m'], m) and r['L'] == L:
            if kind == 'uni' and 'uni' in r: return [r['uni'][k]['Pi'] for k in ('xx', 'xxyy', 'xy')]
            if abs(r['q'] - q) > 1e-12: continue
            if kind == 'tim' and 'tim' in r: return [r['tim'][k]['Pi'] for k in ('xx', 'xxyy', 'xy')]
            if kind == 'lapse' and 'lapse' in r: return r['lapse']['x']['Pi'] - r['lapse']['uni']['Pi']
            if kind in VEC and 'gauge' in r and kind in r['gauge']: return r['gauge'][kind]['Pi']
    for r in G112:
        if eq(r['m'], m) and r['L'] == L:
            if kind == 'uni' and r['kind'] == 'uni': return [r['inv'][k]['Pi'] for k in ('xx', 'xxyy', 'xy')]
            if kind == 'tim' and r['kind'] == 'tim' and eq(r['q'], q): return [r['inv'][k]['Pi'] for k in ('xx', 'xxyy', 'xy')]
            if kind == 'lapse' and r['kind'] == 'lapse' and eq(r['q'], q):
                u = next(s for s in G112 if eq(s['m'], m) and s['L'] == L and s['kind'] == 'uni'); return r['lapse']['Pi'] - u['lapse']['Pi']
    return None


out = {}
for tag, spec, mu, L in (('C01', 'C', 0.1, 20), ('A01', 'A', 0.1, 20), ('C02', 'C', 0.2, 16), ('C005_L28', 'C', 0.05, 28), ('C01_L24', 'C', 0.1, 24)):
    fl = weights(masses(spec, mu)); ktt = (0.0010958 if spec == 'C' else 0.0077693) * mu ** 2
    if any(get(m, L, 'uni') is None for m, _ in fl): out[tag] = 'incomplete (in-run stop)'; continue
    U = [sum(w * get(m, L, 'uni')[i] for m, w in fl) for i in range(3)]; row = dict(weights=[(m, w) for m, w in fl])
    try:
        T = [sum(w * (get(m, L, 'tim')[i] - get(m, L, 'uni')[i]) for m, w in fl) / 1e-4 for i in range(3)]
        Kp = 2 * T[0] - T[1] / 2; Kx = T[2] / 2; row.update(Kp=Kp, Kx=Kx)                   # axial + (J = 1), x (J = 0) along [100]
    except TypeError: Kp = None
    try: KN = sum(w * get(m, L, 'lapse') for m, w in fl) / 1e-4; row.update(KN=KN, oneG=2 * Kp / KN)
    except TypeError: pass
    for g, (qh, xi) in VEC.items():
        e = gt(qh, xi, 0.01); P0 = Jc(U, e); row[g] = dict(r0=P0 / (ktt * mu ** 2))
        try:
            Pq = sum(w * get(m, L, g) for m, w in fl); row[g]['r2'] = (Pq - P0) / 1e-4 / (0.5 * (Kp + Kx))
        except TypeError: pass
    out[tag] = row
(OUT / 'EX-GC113_recompute.json').write_text(json.dumps(out, indent=1, default=float) + '\n'); print(json.dumps(out, indent=1, default=float))

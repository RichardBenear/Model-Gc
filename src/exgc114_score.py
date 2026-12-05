"""EX-GC114 scorer (frozen predictions in spec/EX-GC114_plan.md) -> results/EX-GC114/EX-GC114_results.json.
F(x) per unit-norm x-polarisation (INV['xy'] has norm sqrt 2, hence /2); x = Qhat^2/mu^2, Qhat^2 = 4 sin^2(Q/2).
CVM, our construction."""
import json, sys
from pathlib import Path
import numpy as np
sys.path.insert(0, str(Path(__file__).resolve().parent))
from exgc113 import SPEC
from exgc114 import QM_FULL, QM_GRID, QM_005
ROOT = Path(__file__).resolve().parents[1]; OUT = ROOT / 'results/EX-GC114'
k6 = lambda v: round(v, 6)
R = {}; IM = 0.0
for p in (OUT / 'records').glob('*.json'):
    r = json.loads(p.read_text()); R[(k6(r['m']), r['L'], k6(r['Q']))] = r['resp']['Pi']; IM = max(IM, r['resp']['imag'])


def F(fl, mu, L, qm):
    """fl: [(mass, weight)]; returns x, F for Q/mu in qm (Q > 0), or None if incomplete."""
    xs, Fs = [], []
    for x in qm:
        if x == 0: continue
        Q = x * mu; keys = [(k6(m), L, k6(Q)) for m, _ in fl] + [(k6(m), L, 0.0) for m, _ in fl]
        if not all(k in R for k in keys): continue
        qh = 4 * np.sin(Q / 2) ** 2
        xs.append(qh / mu ** 2); Fs.append(sum(w * (R[(k6(m), L, k6(Q))] - R[(k6(m), L, 0.0)]) for m, w in fl) / 2 / qh)
    return np.array(xs), np.array(Fs)


def bal(spec, mu): return [(f * mu, w) for f, w in SPEC[spec]]


def fits(x, y, xmax=2.25 * 1.0001):
    """Polynomial deg 3, 4 and [2/2] Pade on x <= xmax ((Q/mu)^2 <= 1.5^2 approx); returns callables."""
    s = x <= xmax; xs, ys = x[s], y[s]; out = {}
    for d in (3, 4):
        if len(xs) > d: c = np.polyfit(xs, ys, d); out[f'poly{d}'] = (np.poly1d(c), float(np.polyval(np.polyder(c), 0)))
    if len(xs) >= 5:                                                          # y (1 + b1 x + b2 x^2) = a0 + a1 x + a2 x^2
        A = np.column_stack([np.ones_like(xs), xs, xs ** 2, -ys * xs, -ys * xs ** 2]); a0, a1, a2, b1, b2 = np.linalg.lstsq(A, ys, rcond=None)[0]
        f = lambda t, a0=a0, a1=a1, a2=a2, b1=b1, b2=b2: (a0 + a1 * t + a2 * t ** 2) / (1 + b1 * t + b2 * t ** 2); out['pade22'] = (f, float(a1 - a0 * b1))
    return out


def ghost(f, ymax=4.0):
    """Smallest y in (0, ymax) with f(-y) = 0; sign of dP/dy there vs at y = 0, P(y) = -y f(-y)."""
    ys = np.linspace(1e-4, ymax, 40001); v = np.array([f(-t) for t in ys]); idx = np.where(np.sign(v[:-1]) != np.sign(v[1:]))[0]
    if len(idx) == 0: return None
    i = idx[0]; lo, hi = ys[i], ys[i + 1]
    for _ in range(60):
        mid = 0.5 * (lo + hi); lo, hi = (mid, hi) if np.sign(f(-mid)) == np.sign(f(-lo)) else (lo, mid)
    y0 = 0.5 * (lo + hi); P = lambda t: -t * f(-t); h = 1e-6
    dP0 = (P(h) - P(0)) / h; dPg = (P(y0 + h) - P(y0 - h)) / (2 * h)
    return dict(m_over_mu=float(np.sqrt(y0)), ghost=bool(np.sign(dPg) != np.sign(dP0)), dP0=float(dP0), dPg=float(dPg))


res = {}
for tag, spec, mu, L, qm in (('C01', 'C', 0.1, 20, QM_FULL), ('A01', 'A', 0.1, 20, QM_FULL), ('C005', 'C', 0.05, 24, QM_005), ('ferm01', None, 0.1, 20, QM_FULL)):
    fl = [(0.1, 1)] if spec is None else bal(spec, mu); x, y = F(fl, mu, L, qm)
    if len(x) == 0: res[tag] = 'missing'; continue
    ft = fits(x, y); row = dict(x=x.tolist(), F=y.tolist(), fits={})
    for k, (f, d0) in ft.items(): row['fits'][k] = dict(F0=float(f(0)), dF0=d0, ghost=ghost(f))
    res[tag] = row
# S1
g = json.loads((ROOT / 'results/EX-GC113/records/m0.100000_L20_all_q0.01.json').read_text())['tim']['xy']['Pi']
s1a = abs(R.get((0.1, 20, 0.01), np.nan) / g - 1)
s1c = {}
for xq in (0.5, 1.5):
    a = F(bal('C', 0.1), 0.1, 20, (xq,))[1]; b = F(bal('C', 0.1), 0.1, 24, (xq,))[1]
    s1c[str(xq)] = float(abs(b[0] / a[0] - 1)) if len(a) and len(b) else None
s1d = {}
for tag in ('C01', 'A01', 'C005'):
    if isinstance(res[tag], dict):
        ms = [v['ghost']['m_over_mu'] for v in res[tag]['fits'].values() if v['ghost']]
        s1d[tag] = (max(ms) / min(ms) - 1) if len(ms) >= 2 else (None if not ms else 'single fit only')
S1 = dict(a=s1a, b=IM, c=s1c, d=s1d)
S1['pass'] = bool(s1a <= 1e-12 and IM <= 1e-12 and all(v is not None and v <= 0.005 for v in s1c.values())
                  and all((v is None) or (isinstance(v, float) and v <= 0.05) for v in s1d.values()))
main = lambda tag: res[tag]['fits']['poly4'] if isinstance(res[tag], dict) and 'poly4' in res[tag]['fits'] else None
P0 = dict(dF0=main('ferm01')['dF0']); P0['pass'] = bool(P0['dF0'] < 0)
P1 = dict(F0={t: main(t)['F0'] for t in ('C01', 'A01')}); P1['pass'] = bool(all(v > 0 for v in P1['F0'].values()))
P2 = dict(dF0={t: main(t)['dF0'] for t in ('C01', 'A01')}); P2['pass'] = bool(all(v > 0 for v in P2['dF0'].values()))
gC, gC5 = main('C01')['ghost'], (main('C005') or {}).get('ghost')
P3 = dict(C01=gC, C005=gC5)
P3['pass'] = bool(gC and gC['ghost'] and 1.2 <= gC['m_over_mu'] <= 1.8 and gC5 and abs(gC5['m_over_mu'] / gC['m_over_mu'] - 1) <= 0.05)
gA = main('A01')['ghost']; P4 = dict(A01=gA); P4['pass'] = bool(gA is None or gA['m_over_mu'] >= 1.8)
out = dict(S1=S1, P0=P0, P1=P1, P2=P2, P3=P3, P4=P4, data=res, cpu_h=sum(json.loads(p.read_text())['cpu_s'] for p in (OUT / 'records').glob('*.json')) / 3600)
(OUT / 'EX-GC114_results.json').write_text(json.dumps(out, indent=1, default=float) + '\n')
for k in ('S1', 'P0', 'P1', 'P2', 'P3', 'P4'): print(k, 'pass' if out[k]['pass'] else 'FAIL', json.dumps({a: b for a, b in out[k].items() if a != 'pass'}, default=float))
for t, v in res.items():
    if isinstance(v, dict): print(t, 'F/F0', np.round(np.array(v['F']) / v['fits']['poly4']['F0'], 4).tolist() if 'poly4' in v['fits'] else v['F'], {k: (round(f['F0'], 9), round(f['dF0'], 9), f['ghost'] and round(f['ghost']['m_over_mu'], 4)) for k, f in v['fits'].items()})
print('cpu_h', out['cpu_h'])

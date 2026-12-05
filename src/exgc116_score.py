"""EX-GC116 scorer (frozen predictions in spec/EX-GC116_plan.md) -> results/EX-GC116/EX-GC116_results.json.
Fermions: spinor-coupled records (results/EX-GC116/records); bosons: Hodge (GC114 temporal records, GC113 invariant records,
EX-GC116 spatial records). Q = 0 values from GC114/GC113 (V_R vanishes at q = 0; checks.json). CVM, our construction."""
import json, sys
from pathlib import Path
import numpy as np
sys.path.insert(0, str(Path(__file__).resolve().parent))
from exgc104 import tt_basis, DIRS
from exgc113 import SPEC
from exgc116 import MU, FERM, BOS, QM, QS, SPATIAL
ROOT = Path(__file__).resolve().parents[1]; OUT = ROOT / 'results/EX-GC116'; k6 = lambda v: round(v, 6)
NEW = {}
for p in (OUT / 'records').glob('*.json'):
    r = json.loads(p.read_text()); NEW[(r['kind'], k6(r['m']), r['L'], k6(r['Q']), r['label'], r['spin'])] = r['resp']
G114 = {}
for p in (ROOT / 'results/EX-GC114/records').glob('*.json'):
    r = json.loads(p.read_text()); G114[(k6(r['m']), r['L'], k6(r['Q']))] = r['resp']['Pi']
G113 = {k6(m): json.loads((ROOT / f'results/EX-GC113/records/m{m:.6f}_L20_all_q0.01.json').read_text()) for m in (*FERM, *BOS)}
CH = json.loads((OUT / 'checks.json').read_text())
unit = 1 / (120 * 16 * np.pi ** 2)


def tim(m, L, Q):
    """temporal xy Pi: fermion spinor record, boson GC114 record; Q = 0 from GC114 (or GC113 uni for L 24 m .05)."""
    if Q == 0:
        if (k6(m), L, 0.0) in G114: return G114[(k6(m), L, 0.0)]
        if ('tim', k6(m), L, 0.0, 'xy', True) in NEW: return NEW[('tim', k6(m), L, 0.0, 'xy', True)]['Pi']
        return json.loads((ROOT / f'results/EX-GC113/records/m{m:.6f}_L{L}_uni_q0.json').read_text())['uni']['xy']['Pi']
    if k6(m) in [k6(b) for b in BOS]: return G114.get((k6(m), L, k6(Q)))
    v = NEW.get(('tim', k6(m), L, k6(Q), 'xy', True)); return v and v['Pi']


# ---- P1: single spinor flavour log-mass coefficient
rows = []
for m, L in ((0.05, 24), (0.1, 20), (0.15, 20), (0.2, 20), (0.3, 20)):
    Qs = [q for q in (0.005, 0.01, 0.02) if tim(m, L, q) is not None]
    if len(Qs) < 3 or tim(m, L, 0) is None: continue
    x = np.array([4 * np.sin(q / 2) ** 2 for q in Qs]); F = np.array([(tim(m, L, q) - tim(m, L, 0)) / 2 / xx for q, xx in zip(Qs, x)])
    rows.append(dict(m=m, L=L, dF0=float(np.polyfit(x, F, 2)[-2]), F0=float(np.polyfit(x, F, 2)[-1])))
P1 = dict(rows=rows)
if len(rows) >= 4:
    ms = np.array([r['m'] for r in rows]); ds = np.array([r['dF0'] for r in rows]); A = np.column_stack([np.ones_like(ms), np.log(ms), ms ** 2])
    sol = np.linalg.lstsq(A, ds, rcond=None)[0]; P1.update(s=float(sol[1]), c_eff=float(sol[1] / unit), resid=float(np.abs(ds - A @ sol).max()))
    P1['pass'] = bool(abs(P1['c_eff'] - 24) <= 3)
else: P1['pass'] = False


# ---- P2, P3: balanced C, mu = 0.1, L = 20
def Fbal(L, qm):
    fl = [(f * MU, w) for f, w in SPEC['C']]; xs, ys = [], []
    for x in qm:
        Q = x * MU; v = [tim(m, L, Q) for m, _ in fl]; v0 = [tim(m, L, 0) for m, _ in fl]
        if None in v or None in v0: continue
        qh = 4 * np.sin(Q / 2) ** 2; xs.append(qh / MU ** 2); ys.append(sum(w * (a - b) for (m, w), a, b in zip(fl, v, v0)) / 2 / qh)
    return np.array(xs), np.array(ys)


x, y = Fbal(20, QM); P2 = dict(x=x.tolist(), F=y.tolist())
if len(x) >= 6:
    c = np.polyfit(x, y, 4); f = np.poly1d(c); ys = np.linspace(1e-4, 4, 40001); v = f(-ys)
    P2.update(F0=float(f(0)), dF0=float(np.polyder(f)(0)), min_F_minus=float(v.min()), y_at_min=float(ys[v.argmin()]))
    z = np.where(np.sign(v[:-1]) != np.sign(v[1:]))[0]; P2['zero_m_over_mu'] = float(np.sqrt(ys[z[0]])) if len(z) else None
    P2['pass'] = bool(P2['dF0'] < 0 and P2['zero_m_over_mu'] is None and v.min() > 0)
    # full inverse propagator with the uniform term, reported
    P0 = sum(w * tim(f * MU, 20, 0) for f, w in SPEC['C']) / 2; P2['uniform_Pi0'] = float(P0)
    vf = P0 - ys * MU ** 2 * f(-ys); zf = np.where(np.sign(vf[:-1]) != np.sign(vf[1:]))[0]; P2['full_zeros_m_over_mu'] = [float(np.sqrt(ys[i])) for i in zf]
else: P2['pass'] = False
P3 = dict(F0=P2.get('F0')); P3['pass'] = bool(P3['F0'] is not None and P3['F0'] > 0)


# ---- P4: speeds (q = 0.01), temporal from invariants (cubic symmetry), spatial direct
def inv_tim(m):
    if k6(m) in [k6(b) for b in BOS]: return {k: G113[k6(m)]['tim'][k]['Pi'] for k in ('xx', 'xxyy', 'xy')}
    out = {k: NEW.get(('tim', k6(m), 20, QS, k, True)) for k in ('xx', 'xxyy', 'xy')}
    return None if None in out.values() else {k: v['Pi'] for k, v in out.items()}


def from_inv(Qd, e):
    a = Qd['xx']; b = (Qd['xxyy'] - 2 * a) / 2; cc = Qd['xy'] / 2; e = np.asarray(e)[:3, :3]; de = np.diag(e); off = ~np.eye(3, dtype=bool)
    return a * (de * de).sum() + b * (np.outer(de, de)[off]).sum() + cc * (e * e)[off].sum()


fl = [(f * MU, w) for f, w in SPEC['C']]; P4 = {}
for d, t in SPATIAL:
    e = tt_basis(DIRS[d], 4)[t]; kt = ks = 0.0; ok = True
    for m, w in fl:
        U = {k: G113[k6(m)]['uni'][k]['Pi'] for k in ('xx', 'xxyy', 'xy')}; T = inv_tim(m)
        sp = NEW.get(('spa', k6(m), 20, QS, f'{d}_{t}', k6(m) in [k6(f_) for f_ in FERM]))
        if T is None or sp is None: ok = False; break
        kt += w * (from_inv(T, e) - from_inv(U, e)) / QS ** 2; ks += w * (sp['Pi'] - from_inv(U, e)) / QS ** 2
    P4[f'{d}_{t}'] = dict(K_t=kt, K_s=ks, speed=float(np.sqrt(ks / kt)) if ok and kt > 0 and ks > 0 else None) if ok else None
sp = [v['speed'] for v in P4.values() if v]
P4['pass'] = bool(len(sp) == len(SPATIAL) and all(s is not None and abs(s - 1) <= 0.05 for s in sp))


# ---- S checks
x24, y24 = Fbal(24, (0.5,)); x20, y20 = Fbal(20, (0.5,))
S3 = float(abs(y24[0] / y20[0] - 1)) if len(y24) and len(y20) else None
imag = max([r['imag'] for r in NEW.values()] + [0.0])
S = dict(uniform_equal=CH['uniform_equal'], hodge_limit=CH['hodge_limit'], antiherm=CH['antiherm'], taste=CH['taste'], grid_F_half=S3, imag=imag)
S['pass'] = bool(CH['uniform_equal'] <= 1e-12 and CH['antiherm'] <= 1e-12 and S3 is not None and S3 <= 0.005 and imag <= 1e-12
                 and all(v['plus'] < 1e-3 * v['hodge'] for v in CH['taste'].values()))
out = dict(S=S, P1=P1, P2=P2, P3=P3, P4=P4, cpu_h=sum(json.loads(p.read_text())['cpu_s'] for p in (OUT / 'records').glob('*.json')) / 3600)
(OUT / 'EX-GC116_results.json').write_text(json.dumps(out, indent=1, default=float) + '\n')
for k in ('S', 'P1', 'P2', 'P3', 'P4'):
    print(k, 'pass' if out[k]['pass'] else 'FAIL', json.dumps({a: b for a, b in out[k].items() if a not in ('pass', 'taste', 'rows', 'x', 'F')}, default=float))
print('cpu_h', out['cpu_h'])

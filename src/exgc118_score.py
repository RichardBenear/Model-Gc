"""EX-GC118 scorer (frozen predictions in spec/EX-GC118_plan.md) -> results/EX-GC118/EX-GC118_results.json.
Physical fermions (0.1, 0.2, 0.3) from GC113 (uniform, lapse uniform), GC116 (temporal, spatial), GC117 (lapse x); PV
from EX-GC118 records. CVM, our construction."""
import json, sys
from pathlib import Path
import numpy as np
sys.path.insert(0, str(Path(__file__).resolve().parent))
from exgc104 import tt_basis, DIRS
from exgc118 import MU, PHYS, SETS, QL, QM, SPATIAL, weights
ROOT = Path(__file__).resolve().parents[1]; OUT = ROOT / 'results/EX-GC118'; k6 = lambda v: round(v, 6)
NEW = {(r['kind'], k6(r['m']), r['L'], k6(r['Q']), r['label']): r for r in (json.loads(p.read_text()) for p in (OUT / 'records').glob('*.json'))}
R116 = {(r['kind'], k6(r['m']), r['L'], k6(r['Q']), r['label']): r['resp']['Pi'] for r in (json.loads(p.read_text()) for p in (ROOT / 'results/EX-GC116/records').glob('*.json')) if r['spin']}
R117 = {k6(r['m']): r['resp']['Pi'] for r in (json.loads(p.read_text()) for p in (ROOT / 'results/EX-GC117/records').glob('lapse_*.json'))}
G113 = {k6(m): json.loads((ROOT / f'results/EX-GC113/records/m{m:.6f}_L20_all_q0.01.json').read_text()) for m in PHYS}
phys = [k6(m) for m in PHYS]


def get(kind, m, Q, lab):
    m6 = k6(m)
    if m6 in phys:
        g = G113[m6]
        if kind == 'uni': return g['uni'][lab]['Pi']
        if kind == 'lapse': return g['lapse']['uni']['Pi'] if lab == 'uni' else R117[m6]
        if kind == 'tim' and Q == 0: return g['uni'][lab]['Pi']
        return R116.get((kind, m6, 20, k6(Q), lab))
    if kind == 'tim' and Q == 0: kind = 'uni'
    r = NEW.get((kind, m6, 20, k6(Q), lab)); return r and r['resp']['Pi']


def from_inv(Qd, e):
    a = Qd['xx']; b = (Qd['xxyy'] - 2 * a) / 2; c = Qd['xy'] / 2; e = np.asarray(e)[:3, :3]; de = np.diag(e); off = ~np.eye(3, dtype=bool)
    return a * (de * de).sum() + b * (np.outer(de, de)[off]).sum() + c * (e * e)[off].sum()


def oneG(Ms):
    fl = weights(Ms); e = tt_basis(DIRS['100'], 4)['p']; Kp = KN = 0.0
    for m, w in fl:
        U = {k: get('uni', m, 0, k) for k in ('xx', 'xxyy')}; T = {k: get('tim', m, QL, k) for k in ('xx', 'xxyy')}
        lx, lu = get('lapse', m, QL, 'x'), get('lapse', m, 0, 'uni')
        if None in (*U.values(), *T.values(), lx, lu): return None
        U['xy'] = T['xy'] = 0.0                                          # axial + polarisation does not use xy
        Kp += w * (from_inv(T, e) - from_inv(U, e)) / QL ** 2; KN += w * (lx - lu) / QL ** 2
    return dict(K_plus=Kp, K_N=KN, ratio=2 * Kp / KN)


A, B = oneG(SETS['A']), oneG(SETS['B'])
P3 = dict(A=A); P3['pass'] = bool(A and abs(A['ratio'] / 0.25 - 1) <= 0.05)
P4 = dict(A=A and A['ratio'], B=B and B['ratio']); P4['pass'] = bool(A and B and abs(A['ratio'] - 0.25) < abs(B['ratio'] - 0.25))
fl = weights(SETS['A']); xs, ys = [], []
for x in QM:
    Q = x * MU; v = [get('tim', m, Q, 'xy') for m, _ in fl]; v0 = [get('uni', m, 0, 'xy') for m, _ in fl]
    if None in v or None in v0: continue
    qh = 4 * np.sin(Q / 2) ** 2; xs.append(qh / MU ** 2); ys.append(sum(w * (a - b) for (m, w), a, b in zip(fl, v, v0)) / 2 / qh)
P2 = dict(x=xs, F=ys)
if len(xs) >= 6:
    c = np.polyfit(xs, ys, 4); f = np.poly1d(c); yy = np.linspace(1e-4, 4, 40001); v = f(-yy); z = np.where(np.sign(v[:-1]) != np.sign(v[1:]))[0]
    P2.update(F0=float(f(0)), dF0=float(np.polyder(f)(0)), zero=(float(np.sqrt(yy[z[0]])) if len(z) else None), minF=float(v.min()))
    Pi0 = sum(w * get('uni', m, 0, 'xy') for m, w in fl) / 2; P2['uniform_Pi0'] = float(Pi0); P2['m_g_over_mu_if_tachyonic'] = float(np.sqrt(abs(Pi0) / f(0)) / MU) if f(0) else None
    P2['pass'] = bool(P2['dF0'] < 0 and P2['zero'] is None and P2['minF'] > 0)
else: P2['pass'] = False
P1 = dict(F0=P2.get('F0'), forecast=3.1e-4); P1['pass'] = bool(P1['F0'] is not None and P1['F0'] > 0)
P6 = {}
for d, t in SPATIAL:
    e = tt_basis(DIRS[d], 4)[t]; kt = ks = 0.0; ok = True
    for m, w in fl:
        U = {k: get('uni', m, 0, k) for k in ('xx', 'xxyy', 'xy')}; T = {k: get('tim', m, QL, k) for k in ('xx', 'xxyy', 'xy')}; sp = get('spa', m, QL, f'{d}_{t}')
        if None in (*U.values(), *T.values(), sp): ok = False; break
        kt += w * (from_inv(T, e) - from_inv(U, e)) / QL ** 2; ks += w * (sp - from_inv(U, e)) / QL ** 2
    P6[f'{d}_{t}'] = dict(K_t=kt, K_s=ks, speed=float(np.sqrt(ks / kt)) if ok and kt > 0 and ks > 0 else None) if ok else None
P6['pass'] = bool(all(v and v['speed'] and abs(v['speed'] - 1) <= 0.05 for k, v in P6.items() if k != 'pass'))
# P5 gauge identity on the balanced sum (set A, L = 16)
P5 = {}
try:
    Pq = sum(w * np.array(NEW[('bil', k6(m), 16, k6(0.02), 'g')]['P_re']) for m, w in fl)
    P0 = sum(w * np.array(NEW[('bil', k6(m), 16, 0.0, 'g')]['P_re']) for m, w in fl); dP = Pq - P0
    tt = 0.5 * (abs(dP[12, 12]) + abs(dP[13, 13]))
    for k, lab in ((10, 'xi_t'), (11, 'xi_y')): P5[lab] = dict(rho=float(np.linalg.norm(dP[:10, k]) / tt), gg=float(dP[k, k] / tt))
    P5['TT'] = [float(dP[12, 12]), float(dP[13, 13])]
    P5['pass'] = bool(all(P5[l]['rho'] <= 0.05 for l in ('xi_t', 'xi_y')))
except KeyError as err:
    P5['missing'] = str(err); P5['pass'] = False
imag = max([0.0] + [r['resp']['imag'] for r in NEW.values() if 'resp' in r] + [r['P_im_max'] for r in NEW.values() if 'P_im_max' in r])
out = dict(weights=dict(A=[(m, float(w)) for m, w in weights(SETS['A'])], B=[(m, float(w)) for m, w in weights(SETS['B'])]), P1=P1, P2=P2, P3=P3, P4=P4, P5=P5, P6=P6, imag=imag,
           cpu_h=sum(r['cpu_s'] for r in NEW.values()) / 3600)
(OUT / 'EX-GC118_results.json').write_text(json.dumps(out, indent=1, default=float) + '\n')
for k in ('P1', 'P2', 'P3', 'P4', 'P5', 'P6'):
    print(k, 'pass' if out[k]['pass'] else 'FAIL', json.dumps({a: b for a, b in out[k].items() if a not in ('pass', 'x', 'F')}, default=float))
print('imag', imag, 'cpu_h', out['cpu_h'])

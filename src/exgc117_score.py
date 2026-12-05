"""EX-GC117 scorer (frozen predictions in spec/EX-GC117_plan.md) -> results/EX-GC117/EX-GC117_results.json. CVM, our construction."""
import json, sys
from pathlib import Path
import numpy as np
sys.path.insert(0, str(Path(__file__).resolve().parent))
from exgc104 import tt_basis, DIRS
from exgc113 import SPEC
from exgc117 import FERM, QL, QB, MB, PAIRS
ROOT = Path(__file__).resolve().parents[1]; OUT = ROOT / 'results/EX-GC117'; k6 = lambda v: round(v, 6)
REC = {(r['kind'], k6(r['m']), r['Q'], r['spin']): r for r in (json.loads(p.read_text()) for p in (OUT / 'records').glob('*.json'))}
R116 = {(r['kind'], k6(r['m']), r['label']): r['resp']['Pi'] for r in (json.loads(p.read_text()) for p in (ROOT / 'results/EX-GC116/records').glob('*.json')) if r['L'] == 20 and abs(r['Q'] - 0.01) < 1e-12}
MU = 0.1; fl = [(f * MU, w) for f, w in SPEC['C']]; ferm = [k6(m) for m in FERM]
G113 = {k6(m): json.loads((ROOT / f'results/EX-GC113/records/m{m:.6f}_L20_all_q0.01.json').read_text()) for m, _ in fl}
CH = json.loads((OUT / 'checks.json').read_text())


def from_inv(Qd, e):
    a = Qd['xx']; b = (Qd['xxyy'] - 2 * a) / 2; c = Qd['xy'] / 2; e = np.asarray(e)[:3, :3]; de = np.diag(e); off = ~np.eye(3, dtype=bool)
    return a * (de * de).sum() + b * (np.outer(de, de)[off]).sum() + c * (e * e)[off].sum()


# Q1 one G
Kp = KN = 0.0; ok = True; per = {}
e = tt_basis(DIRS['100'], 4)['p']
for m, w in fl:
    U = {k: G113[k6(m)]['uni'][k]['Pi'] for k in ('xx', 'xxyy', 'xy')}
    if k6(m) in ferm:
        T = {k: R116.get(('tim', k6(m), k)) for k in ('xx', 'xxyy', 'xy')}; lx = REC.get(('lapse', k6(m), QL, True))
        if None in T.values() or lx is None: ok = False; break
        lx = lx['resp']['Pi']
    else:
        T = {k: G113[k6(m)]['tim'][k]['Pi'] for k in ('xx', 'xxyy', 'xy')}; lx = G113[k6(m)]['lapse']['x']['Pi']
    kp = (from_inv(T, e) - from_inv(U, e)) / QL ** 2; kn = (lx - G113[k6(m)]['lapse']['uni']['Pi']) / QL ** 2
    per[f'{m:.6f}'] = dict(w=w, Kp=kp, KN=kn); Kp += w * kp; KN += w * kn
Q1 = dict(K_plus=Kp, K_N=KN, ratio=(2 * Kp / KN) if ok else None, per_flavour=per)
Q1['pass'] = bool(ok and abs(Q1['ratio'] / 0.25 - 1) <= 0.05)


# Q2/Q3 gauge identity
def gauge(spin):
    a = REC.get(('bil', k6(MB), QB, spin)); b = REC.get(('bil', k6(MB), 0.0, True))
    if a is None or b is None: return None
    Pq, P0 = np.array(a['P_re']), np.array(b['P_re']); dP = Pq - P0
    tt = 0.5 * (abs(dP[14, 14]) + abs(dP[15, 15])); out = {}
    for k in range(4):
        v = dP[:10, 10 + k]; vu = Pq[:10, 10 + k]
        out[f'xi{k}'] = dict(rho=float(np.linalg.norm(v) / tt), rho_unsub=float(np.linalg.norm(vu) / tt), v=v.tolist(), gg=float(dP[10 + k, 10 + k] / tt))
    out['TT'] = [float(dP[14, 14]), float(dP[15, 15])]; out['imag'] = max(a['P_im_max'], b['P_im_max']); return out


Q2 = dict(spin=gauge(True)); Q3 = dict(hodge=gauge(False))
Q2['pass'] = bool(Q2['spin'] and all(Q2['spin'][f'xi{k}']['rho'] <= 0.02 for k in range(4)))
Q3['pass'] = bool(Q3['hodge'] and all(Q3['hodge'][f'xi{k}']['rho'] <= 0.02 for k in range(4)))
imag = max([0.0] + [r['P_im_max'] for r in REC.values() if 'P_im_max' in r] + [r['resp']['imag'] for r in REC.values() if 'resp' in r])
S = dict(checks={k: v for k, v in CH.items() if k != 'cpu_s'}, imag=imag)
S['pass'] = bool(all(max(v['diag'], v['polar'], v['imag']) <= 1e-12 for k, v in CH.items() if k != 'cpu_s') and imag <= 1e-12)
out = dict(S=S, Q1=Q1, Q2=Q2, Q3=Q3, cpu_h=sum(r['cpu_s'] for r in REC.values()) / 3600)
(OUT / 'EX-GC117_results.json').write_text(json.dumps(out, indent=1, default=float) + '\n')
for k in ('S', 'Q1', 'Q2', 'Q3'):
    v = out[k]; print(k, 'pass' if v['pass'] else 'FAIL')
print('ratio', Q1['ratio'], 'Kp', Kp, 'KN', KN)
for lab, g in (('spin', Q2['spin']), ('hodge', Q3['hodge'])):
    if g: print(lab, {k: (round(g[k]['rho'], 5), round(g[k]['rho_unsub'], 4), round(g[k]['gg'], 5)) for k in g if k.startswith('xi')}, 'TT', g['TT'])
print('cpu_h', out['cpu_h'])

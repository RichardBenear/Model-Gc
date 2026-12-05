"""EX-GC119 scorer (frozen predictions in spec/EX-GC119_plan.md) -> results/EX-GC119/EX-GC119_results.json.
Per-mass records: physical fermions (GC113/116/117), PV 0.4-0.6 (GC118), PV 0.7-0.8 (GC119). CVM, our construction."""
import json, sys
from pathlib import Path
import numpy as np
sys.path.insert(0, str(Path(__file__).resolve().parent))
from exgc104 import tt_basis, DIRS
from exgc118 import MU, PHYS, QL, QM, SPATIAL
from exgc119 import DESIGNS, weights
ROOT = Path(__file__).resolve().parents[1]; OUT = ROOT / 'results/EX-GC119'; k6 = lambda v: round(v, 6)
NEW = {}
for d in ('EX-GC118', 'EX-GC119'):
    for p in (ROOT / 'results' / d / 'records').glob('*.json'):
        r = json.loads(p.read_text()); NEW[(r['kind'], k6(r['m']), r['L'], k6(r['Q']), r['label'])] = r
R116 = {(r['kind'], k6(r['m']), r['L'], k6(r['Q']), r['label']): r['resp']['Pi'] for r in (json.loads(p.read_text()) for p in (ROOT / 'results/EX-GC116/records').glob('*.json')) if r['spin']}
R117 = {k6(r['m']): r['resp']['Pi'] for r in (json.loads(p.read_text()) for p in (ROOT / 'results/EX-GC117/records').glob('lapse_*.json'))}
G113 = {k6(m): json.loads((ROOT / f'results/EX-GC113/records/m{m:.6f}_L20_all_q0.01.json').read_text()) for m in PHYS}
phys = [k6(m) for m in PHYS]


def get(kind, m, Q, lab):
    m6 = k6(m)
    if m6 in phys:
        g = G113[m6]
        if kind == 'uni' or (kind == 'tim' and Q == 0): return g['uni'][lab]['Pi']
        if kind == 'lapse': return g['lapse']['uni']['Pi'] if lab == 'uni' else R117[m6]
        return R116.get((kind, m6, 20, k6(Q), lab))
    if kind == 'tim' and Q == 0: kind = 'uni'
    r = NEW.get((kind, m6, 20, k6(Q), lab)); return r and r['resp']['Pi']


def from_inv(Qd, e):
    a = Qd['xx']; b = (Qd['xxyy'] - 2 * a) / 2; c = Qd['xy'] / 2; e = np.asarray(e)[:3, :3]; de = np.diag(e); off = ~np.eye(3, dtype=bool)
    return a * (de * de).sum() + b * (np.outer(de, de)[off]).sum() + c * (e * e)[off].sum()


def evaluate(fl):
    o = {}
    try:
        e = tt_basis(DIRS['100'], 4)['p']; Kp = KN = 0.0
        for m, w in fl:
            U = {k: get('uni', m, 0, k) for k in ('xx', 'xxyy', 'xy')}; T = {k: get('tim', m, QL, k) for k in ('xx', 'xxyy', 'xy')}
            Kp += w * (from_inv(T, e) - from_inv(U, e)) / QL ** 2; KN += w * (get('lapse', m, QL, 'x') - get('lapse', m, 0, 'uni')) / QL ** 2
        o['oneG'] = 2 * Kp / KN
        xs, ys = [], []
        for x in QM:
            Q = x * MU; qh = 4 * np.sin(Q / 2) ** 2; xs.append(qh / MU ** 2); ys.append(sum(w * (get('tim', m, Q, 'xy') - get('uni', m, 0, 'xy')) for m, w in fl) / 2 / qh)
        f = np.poly1d(np.polyfit(xs, ys, 4)); yy = np.linspace(1e-4, 4, 40001); v = f(-yy); z = np.where(np.sign(v[:-1]) != np.sign(v[1:]))[0]
        o.update(F0=float(f(0)), dF0=float(np.polyder(f)(0)), zero=(float(np.sqrt(yy[z[0]])) if len(z) else None), minF=float(v.min()))
        Pi0 = sum(w * get('uni', m, 0, 'xy') for m, w in fl) / 2; o['Pi0'] = float(Pi0); o['m_g_over_mu'] = float(np.sqrt(abs(Pi0) / f(0)) / MU); o['tachyonic'] = bool(Pi0 < 0)
        sp = {}
        for d, t in SPATIAL:
            e2 = tt_basis(DIRS[d], 4)[t]; kt = ks = 0.0
            for m, w in fl:
                U = {k: get('uni', m, 0, k) for k in ('xx', 'xxyy', 'xy')}; T = {k: get('tim', m, QL, k) for k in ('xx', 'xxyy', 'xy')}
                kt += w * (from_inv(T, e2) - from_inv(U, e2)) / QL ** 2; ks += w * (get('spa', m, QL, f'{d}_{t}') - from_inv(U, e2)) / QL ** 2
            sp[f'{d}_{t}'] = float(np.sqrt(ks / kt)) if kt > 0 and ks > 0 else None
        o['speeds'] = sp
        Pq = sum(w * np.array(NEW[('bil', k6(m), 16, k6(0.02), 'g')]['P_re']) for m, w in fl)
        P0 = sum(w * np.array(NEW[('bil', k6(m), 16, 0.0, 'g')]['P_re']) for m, w in fl); dP = Pq - P0; tt = 0.5 * (abs(dP[12, 12]) + abs(dP[13, 13]))
        o['gauge'] = dict(xi_t=float(np.linalg.norm(dP[:10, 10]) / tt), xi_y=float(np.linalg.norm(dP[:10, 11]) / tt))
    except (KeyError, TypeError) as err:
        o['missing'] = repr(err)
    return o


res = {d: dict(weights=[(m, float(w)) for m, w in weights(d)], **evaluate(weights(d))) for d in DESIGNS}
g118 = json.loads((ROOT / 'results/EX-GC118/EX-GC118_results.json').read_text())['P2']['m_g_over_mu_if_tachyonic']
M6 = res['M6']
U1 = dict(m_g_M6=M6.get('m_g_over_mu'), m_g_GC118=g118); U1['pass'] = bool(M6.get('m_g_over_mu') is not None and M6['m_g_over_mu'] < 0.5 * g118)
U2 = {d: abs(res[d].get('Pi0', np.inf)) for d in DESIGNS}; U2['pass'] = bool(min(DESIGNS, key=lambda d: U2[d]) == 'both')
U3 = dict(F0=M6.get('F0'), dF0=M6.get('dF0'), zero=M6.get('zero'), oneG=M6.get('oneG'), speeds=M6.get('speeds'), gauge=M6.get('gauge'))
U3['pass'] = bool('missing' not in M6 and M6['F0'] > 0 and M6['dF0'] < 0 and M6['zero'] is None and M6['minF'] > 0 and abs(M6['oneG'] / 0.25 - 1) <= 0.05
                  and all(s is not None and abs(s - 1) <= 0.05 for s in M6['speeds'].values()) and all(v <= 0.05 for v in M6['gauge'].values()))
imag = max([0.0] + [r['resp']['imag'] for r in NEW.values() if 'resp' in r] + [r['P_im_max'] for r in NEW.values() if 'P_im_max' in r])
out = dict(designs=res, U1=U1, U2=U2, U3=U3, imag=imag, cpu_h=sum(json.loads(p.read_text())['cpu_s'] for p in (OUT / 'records').glob('*.json')) / 3600)
(OUT / 'EX-GC119_results.json').write_text(json.dumps(out, indent=1, default=float) + '\n')
for k in ('U1', 'U2', 'U3'): print(k, 'pass' if out[k]['pass'] else 'FAIL', json.dumps({a: b for a, b in out[k].items() if a != 'pass'}, default=float))
for d, v in res.items(): print(d, {a: b for a, b in v.items() if a != 'weights'})
print('imag', imag, 'cpu_h', out['cpu_h'])

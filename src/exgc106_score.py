"""EX-GC106 scoring (plan S1, A1-A3, B1-B3) -> results/EX-GC106/EX-GC106_results.json.
Our construction; not LaViolette's Model G and not Chain Theory."""
import json, sys
from pathlib import Path
import numpy as np, scipy.linalg as sl
sys.path.insert(0, str(Path(__file__).resolve().parent))
from exgc104 import tt_basis, from_inv, DIRS
from exgc106 import QA, DIRA, MB, JB
ROOT = Path(__file__).resolve().parents[1]; OUT = ROOT / 'results/EX-GC106'; REC = OUT / 'records'
R = [json.loads(p.read_text()) for p in REC.glob('*.json')]
A = {(r['m'], r['Lp'], r['dir'], r['tensor']): r for r in R if r['part'] == 'A'}
B = {(r['m'], r['L'], r['kind'], r['key'], r['j']): r for r in R if r['part'] == 'B'}
CH = json.loads((OUT / 'checks.json').read_text())
G105 = json.loads((ROOT / 'results/EX-GC105/EX-GC105_results.json').read_text())['stage2']


def fit(k2, P):
    Xm = np.stack([k2, k2 ** 2], 1); return float(np.linalg.lstsq(Xm, P, rcond=None)[0][0])


def fitmat(k2, Ps):
    return np.array([[fit(k2, Ps[:, a, b]) for b in range(2)] for a in range(2)])


def speeds(K, kap):
    c2 = np.sort(np.real_if_close(sl.eig(K, kap)[0]))
    return [float(np.sqrt(v)) if np.isreal(v) and v > 0 else None for v in c2]


# ---------------- Part A ----------------
tabA = {}; q2 = np.array(QA) ** 2
for (m, Lp, dn, tk), r in A.items():
    z = r['res']['0']; d = {k: fit(q2, np.array([r['res'][f'{q:g}'][k] - z[k] for q in QA])) for k in ('Pi', 'contact', 'pair')}
    pl = [r['res'][f'{q:g}']['pole'] for q in QA]; om = [p['omega'] for p in pl]
    cq = [w / q if w is not None else None for w, q in zip(om, QA)]
    c0 = float(np.polyfit(q2, cq, 1)[1]) if all(c is not None for c in cq) else None
    Zk = [p['Z'] * z['kappa_t'] if p['Z'] is not None else None for p in pl]
    Zk0 = float(np.polyfit(q2, Zk, 1)[1]) if all(x is not None for x in Zk) else None
    tabA[f'{m:g}_{Lp}_{dn}_{tk}'] = dict(K=d['Pi'], K_contact=d['contact'], K_pair=d['pair'], kappa0=z['kappa_t'],
                                         c_fit=float(np.sqrt(d['Pi'] / z['kappa_t'])) if d['Pi'] > 0 else None, c_q=cq, c_direct=c0,
                                         Zkappa_q=Zk, Zkappa0=Zk0, gap_frac=[(p['omega'] / p['gap'] if p['omega'] else None) for p in pl],
                                         growth=[p['growth'] for p in pl])
LPh = max(k[1] for k in A)
mA = sorted({k[0] for k in A})
keyA = lambda m, dn, tk: f'{m:g}_{max(k[1] for k in A if k[0] == m)}_{dn}_{tk}'
A1 = {f'{m:g}_{dn}_{tk}': dict(K=tabA[keyA(m, dn, tk)]['K'], growth=tabA[keyA(m, dn, tk)]['growth']) for m in mA for dn in DIRA for tk in ('p', 'x')}
A1['pass'] = bool(all(v['K'] > 0 and all(g is None for g in v['growth']) for v in A1.values() if isinstance(v, dict)) and set(mA) == {0.2, 0.5})
A2 = {}
for m in mA:
    for dn in DIRA:
        for tk in ('p', 'x'):
            t = tabA[keyA(m, dn, tk)]
            A2[f'{m:g}_{dn}_{tk}'] = dict(c_direct=t['c_direct'], c_fit=t['c_fit'], rel=(t['c_direct'] / t['c_fit'] - 1) if t['c_direct'] and t['c_fit'] else None, Zkappa0=t['Zkappa0'])
A2['pass'] = bool(all(v['rel'] is not None and abs(v['rel']) <= 0.01 and abs(v['Zkappa0'] - 1) <= 0.05 for v in A2.values() if isinstance(v, dict)))
A3 = {}
for m in mA:
    for tk in ('p', 'x'):
        c105 = G105[f'W_{m:g}_{tk}']['speed']; cd = tabA[keyA(m, '100', tk)]['c_direct']
        A3[f'{m:g}_{tk}'] = dict(c_direct=cd, c_GC105=c105, rel=(cd / c105 - 1) if cd else None)
A3['pass'] = bool(all(v['rel'] is not None and abs(v['rel']) <= 0.10 for v in A3.values() if isinstance(v, dict)) and set(mA) == {0.2, 0.5})
gridA = {f'{m:g}_{dn}_{tk}': abs(tabA[f'{m:g}_64_{dn}_{tk}']['K'] / tabA[f'{m:g}_48_{dn}_{tk}']['K'] - 1) for m in mA for dn in DIRA for tk in ('p', 'x') if f'{m:g}_64_{dn}_{tk}' in tabA and f'{m:g}_48_{dn}_{tk}' in tabA}

# ---------------- Part B ----------------
tabB = {}
for m in MB:
    for L in sorted({k[1] for k in B}):
        try:
            Q = {j: {k: B[(m, L, 'inv', k, j)]['Pi'] for k in ('xx', 'xxyy', 'xy')} for j in JB}
            lap = np.array([B[(m, L, 'lapse', 'x', j)]['Pi'] for j in JB])
        except KeyError:
            continue
        q0 = np.array([B[(m, L, 'inv', 'xx', j)]['k2'] for j in (1, 2, 3)]); KN = fit(np.array([B[(m, L, 'lapse', 'x', j)]['k2'] for j in (1, 2, 3)]), lap[1:] - lap[0])
        for dn in ('100', '110', '111'):
            Bt = tt_basis(DIRS[dn], 4); M = lambda j: np.array([[from_inv(Q[j], Bt[a], Bt[b]) for b in 'px'] for a in 'px'])
            Pt = np.array([M(j) - M(0) for j in (1, 2, 3)]); kap = fitmat(q0, Pt); kap1 = Pt[0] / q0[0]
            if dn == '100': K, K1, Pr = kap.copy(), kap1.copy(), Pt
            else:
                try: rs = [B[(m, L, 'sp', dn, j)] for j in (1, 2, 3)]
                except KeyError: continue
                Pr = np.array([np.array(r['Pi']) - M(0) for r in rs]); k2 = np.array([r['k2'] for r in rs]); K = fitmat(k2, Pr); K1 = Pr[0] / k2[0]
            tabB[f'{m:g}_{L}_{dn}'] = dict(K=K.tolist(), kappa=kap.tolist(), eigK=np.linalg.eigvalsh(K).tolist(), eigkap=np.linalg.eigvalsh(kap).tolist(),
                                          speeds=speeds(K, kap), speeds_j1=speeds(K1, kap1), K_N=KN, KT_over_KN_plus=2 * K[0, 0] / KN,
                                          KT_over_KN_cross=2 * K[1, 1] / KN, minPiren=float(min(np.linalg.eigvalsh(p).min() for p in Pr)))
LBh = max(k[1] for k in B); LBl = min(k[1] for k in B)
B1 = {f'{m:g}_{dn}': dict(eigkap=tabB[f'{m:g}_{LBh}_{dn}']['eigkap'], eigK=tabB[f'{m:g}_{LBh}_{dn}']['eigK']) for m in MB for dn in ('100', '110', '111') if f'{m:g}_{LBh}_{dn}' in tabB}
B1['pass'] = bool(len(B1) == 6 and all(min(v['eigkap']) > 0 and min(v['eigK']) > 0 for v in B1.values()))
B2 = {f'{m:g}_{dn}': dict(speeds=tabB[f'{m:g}_{LBh}_{dn}']['speeds'], speeds_L12=tabB.get(f'{m:g}_{LBl}_{dn}', {}).get('speeds')) for m in MB for dn in ('110', '111') if f'{m:g}_{LBh}_{dn}' in tabB}
for v in B2.values():
    v['L_change'] = [abs(a / b - 1) if a and b else None for a, b in zip(v['speeds'], v['speeds_L12'] or [None, None])]
B2['pass'] = bool(B1['pass'] and len(B2) == 4 and all(s is not None and abs(s - 1) <= 0.05 for v in B2.values() for s in v['speeds']) and all(x is not None and x < 0.02 for v in B2.values() for x in v['L_change']))
B3 = {f'{m:g}': tabB[f'{m:g}_{LBh}_100']['KT_over_KN_plus'] for m in MB if f'{m:g}_{LBh}_100' in tabB}
B3['pass'] = bool(B1['pass'] and len(B3) == 2 and all(abs(v - 0.25) <= 0.025 for v in B3.values()))
c = CH
S1 = dict(a=c['a'], b=c['b'], c=max(v['rel'] for v in c['c'].values()), d=max(gridA.values()) if gridA else None, e=c['e'],
          imag=max(r.get('imag', 0) for r in R if r['part'] == 'B'))
S1['pass'] = bool(max(c['a'].values()) <= 1e-12 and c['b']['W_vs_GC105_stage2'] <= 1e-7 and S1['c'] <= 1e-6 and S1['d'] is not None and S1['d'] <= 1e-3
                  and max(c['e'].values()) <= 1e-10 and S1['imag'] <= 1e-12)
out = dict(S1=S1, A1=A1, A2=A2, A3=A3, B1=B1, B2=B2, B3=B3, partA=tabA, partB=tabB, gridA=gridA, cpu_h=sum(r['cpu_s'] for r in R) / 3600, n_records=len(R))
(OUT / 'EX-GC106_results.json').write_text(json.dumps(out, indent=1, default=str) + '\n')
for k in ('S1', 'A1', 'A2', 'A3', 'B1', 'B2', 'B3'): print(k, 'pass' if out[k]['pass'] else 'FAIL')
for k, v in tabA.items(): print('A', k, {a: (np.round(b, 5).tolist() if b is not None and not isinstance(b, (str,)) else b) for a, b in v.items() if a not in ('growth',)})
for k, v in tabB.items(): print('B', k, 'c', np.round([s or np.nan for s in v['speeds']], 4), 'c_j1', np.round([s or np.nan for s in v['speeds_j1']], 4), 'eigK', np.round(v['eigK'], 5), 'eigkap', np.round(v['eigkap'], 5), 'KT/KN+ %.4f' % v['KT_over_KN_plus'], 'KN %.3f' % v['K_N'])
print('cpu_h', out['cpu_h'], 'records', len(R))

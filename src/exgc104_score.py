"""EX-GC104 scoring (plan C1-C5) -> results/EX-GC104/EX-GC104_results.json. Part A K_N from GC102's scored results.
Our construction; not LaViolette's Model G and not Chain Theory."""
import json, sys
from pathlib import Path
import numpy as np, scipy.linalg as sl
sys.path.insert(0, str(Path(__file__).resolve().parent))
from exgc104 import tt_basis, from_inv, DIRS, MS, JS
from scipy.optimize import brentq
ROOT = Path(__file__).resolve().parents[1]; OUT = ROOT / 'results/EX-GC104'; REC = OUT / 'records'
R = [json.loads(p.read_text()) for p in REC.glob('*.json')]
A = {(r['m'], r['L'], r['dir'], r['j']): r for r in R if r['part'] == 'A'}
B = {(r['m'], r['L'], r['kind'], r['key'], r['j']): r for r in R if r['part'] == 'B'}
G102 = json.loads((ROOT / 'results/EX-GC102/EX-GC102_results.json').read_text())['table']
CH = json.loads((OUT / 'checks.json').read_text())


def fit(k2, P):
    X = np.stack([k2, k2 ** 2], 1); return float(np.linalg.lstsq(X, P, rcond=None)[0][0])


def fitmat(k2, Ps):
    return np.array([[fit(k2, Ps[:, a, b]) for b in range(2)] for a in range(2)])


def speeds(K, kap):
    c2 = np.sort(np.real_if_close(sl.eig(K, kap)[0]))
    return [float(np.sqrt(v)) if np.isreal(v) and v > 0 else None for v in c2], [complex(v).real if np.isreal(v) else str(complex(v)) for v in c2]


# ---------------- Part A ----------------
tabA = {}
for m in MS:
    for L in sorted({k[1] for k in A}):
        for dn in DIRS:
            rs = [A[(m, L, dn, j)] for j in JS]; P0 = np.array(rs[0]['Pi']); kap = np.array(rs[0]['kappa_t'])
            k2 = np.array([r['k2'] for r in rs[1:]]); Pr = np.array([np.array(r['Pi']) - P0 for r in rs[1:]]); K = fitmat(k2, Pr)
            c, c2 = speeds(K, kap); lon = {t: (rs[1]['Pi_lon'][t] - rs[0]['Pi_lon'][t]) / (K[0, 0] * rs[1]['k2']) for t in ('lt', 'll')}
            tabA[f'{m:g}_{L}_{dn}'] = dict(K=K.tolist(), kappa0=kap.tolist(), Pi0=P0.tolist(), speeds=c, c2=c2, eigK=np.linalg.eigvalsh(K).tolist(),
                                          eigkap=np.linalg.eigvalsh(kap).tolist(), minPiren=float(min(np.linalg.eigvalsh(p).min() for p in Pr)),
                                          KT_over_KN_plus=2 * K[0, 0] / G102[f'{m:g}_{L}']['K'], KT_over_KN_cross=2 * K[1, 1] / G102[f'{m:g}_{L}']['K'], lon_ratio_j1=lon)
# pole reading
poles = {}
for m in MS:
    L = max(k[1] for k in A); r1, r0 = A[(m, L, '100', 1)], A[(m, L, '100', 0)]
    for i, t in enumerate(('p', 'x')):
        g = np.array(r1[f'pole_{t}']['g_summed']); Dl = np.array(r1[f'pole_{t}']['Delta_unique']); Pren = r1['Pi'][i][i] - r0['Pi'][i][i]
        DR = lambda w: Pren - 2 * (g * w * w / (Dl * (Dl ** 2 - w * w))).sum(); gap = float(Dl.min()); out = dict(Pi_ren=Pren, gap=gap)
        try:
            w = brentq(DR, 1e-9, gap * (1 - 1e-9)); h = 1e-6 * w; out.update(root=w, Z=float(-1 / ((DR(w + h) - DR(w - h)) / (2 * h * 2 * w))))
        except ValueError:
            out.update(root=None)
        poles[f'{m:g}_{L}_{t}'] = out

# ---------------- Part B ----------------
tabB = {}
for m in MS:
    for L in sorted({k[1] for k in B}):
        Q = {j: {k: B[(m, L, 'inv', k, j)]['Pi'] for k in ('xx', 'xxyy', 'xy')} for j in JS}
        q0 = np.array([B[(m, L, 'inv', 'xx', j)]['k2'] for j in (1, 2, 3)])
        lap = np.array([B[(m, L, 'lapse', 'x', j)]['Pi'] for j in JS]); KN = fit(np.array([B[(m, L, 'lapse', 'x', j)]['k2'] for j in (1, 2, 3)]), lap[1:] - lap[0])
        for dn in DIRS:
            Bt = tt_basis(DIRS[dn], 4); M = lambda j: np.array([[from_inv(Q[j], Bt[a], Bt[b]) for b in 'px'] for a in 'px'])
            kap = fitmat(q0, np.array([M(j) - M(0) for j in (1, 2, 3)]))
            if dn == '100': K = kap.copy(); minP = float(min(np.linalg.eigvalsh(M(j) - M(0)).min() for j in (1, 2, 3)))
            else:
                rs = [B[(m, L, 'sp', dn, j)] for j in (1, 2, 3)]; Pr = np.array([np.array(r['Pi']) - M(0) for r in rs])
                K = fitmat(np.array([r['k2'] for r in rs]), Pr); minP = float(min(np.linalg.eigvalsh(p).min() for p in Pr))
            c, c2 = speeds(K, kap)
            tabB[f'{m:g}_{L}_{dn}'] = dict(K=K.tolist(), kappa=kap.tolist(), Pi0=M(0).tolist(), speeds=c, c2=c2, eigK=np.linalg.eigvalsh(K).tolist(),
                                          eigkap=np.linalg.eigvalsh(kap).tolist(), minPiren=minP, K_N=KN,
                                          KT_over_KN_plus=2 * K[0, 0] / KN, KT_over_KN_cross=2 * K[1, 1] / KN)
LA = max(k[1] for k in A); LB = max(k[1] for k in B); LB0 = min(k[1] for k in B)

# ---------------- scores ----------------
C1 = dict(checks=CH); C1['pass'] = bool(CH['pass'])
C2 = dict(rows={k: dict(eigK=v['eigK'], eigkap=v['eigkap'], minPiren=v['minPiren']) for k, v in tabA.items()})
C2['pass'] = bool(all(min(v['eigK']) > 0 and min(v['eigkap']) > 0 and v['minPiren'] > 0 for v in tabA.values()))
allc = {m: [s for dn in DIRS for s in tabA[f'{m:g}_{LA}_{dn}']['speeds']] for m in MS}
C3 = dict(speeds={m: {dn: tabA[f'{m:g}_{LA}_{dn}']['speeds'] for dn in DIRS} for m in MS})
C3['pass'] = bool(all(all(s is not None and s > 1.5 for s in allc[m]) and max(allc[m]) / min(allc[m]) > 1.05 for m in MS))
C4 = dict(speeds={m: {dn: tabB[f'{m:g}_{LB}_{dn}']['speeds'] for dn in DIRS} for m in MS}, scored_L=LB, prev_L=LB0)
ch = []
for m in MS:
    for dn in DIRS:
        for a, b in zip(tabB[f'{m:g}_{LB}_{dn}']['speeds'], tabB[f'{m:g}_{LB0}_{dn}']['speeds']):
            ch.append(abs(a / b - 1) if (a and b) else None)
C4['L_change'] = ch
C4['pass'] = bool(all(s is not None and abs(s - 1) <= 0.05 for m in MS for dn in DIRS for s in tabB[f'{m:g}_{LB}_{dn}']['speeds']) and all(x is not None and x < 0.02 for x in ch))
C5 = dict(ratio={m: dict(plus=tabB[f'{m:g}_{LB}_100']['KT_over_KN_plus'], cross=tabB[f'{m:g}_{LB}_100']['KT_over_KN_cross']) for m in MS})
C5['pass'] = bool(all(abs(v - 0.25) <= 0.025 for d in C5['ratio'].values() for v in d.values()))
out = dict(C1=C1, C2=C2, C3=C3, C4=C4, C5=C5, partA=tabA, partB=tabB, poles=poles, cpu_h=sum(r['cpu_s'] for r in R) / 3600)
(OUT / 'EX-GC104_results.json').write_text(json.dumps(out, indent=1, default=str) + '\n')
for k in ('C1', 'C2', 'C3', 'C4', 'C5'): print(k, out[k]['pass'])
print('C3', C3['speeds']); print('C4', C4['speeds'], 'L change', np.round([x if x is not None else np.nan for x in ch], 4)); print('C5', C5['ratio'])
for k, v in tabA.items(): print('A', k, 'K', np.round(v['K'], 5).tolist(), 'kap', np.round(v['kappa0'], 5).tolist(), 'c', v['speeds'], v['c2'], 'KT/KN+', round(v['KT_over_KN_plus'], 4), 'lon', {a: round(b, 3) for a, b in v['lon_ratio_j1'].items()})
for k, v in tabB.items(): print('B', k, 'K', np.round(v['K'], 5).tolist(), 'kap', np.round(v['kappa'], 5).tolist(), 'c', v['speeds'], v['c2'], 'KN', round(v['K_N'], 4))
print('poles', poles); print('cpu_h', out['cpu_h'])

"""EX-GC138 scorer (forecasts frozen in spec/EX-GC138_plan.md) -> results/EX-GC138/EX-GC138_results.json."""
import json, sys
from pathlib import Path
import numpy as np
from scipy.stats import chi2
ROOT = Path(__file__).resolve().parents[1]; OUT = ROOT / 'results/EX-GC138'; REC = OUT / 'records'
PV = [(0.3, 1.0), (0.6, -2.0), (0.9, 9 / 7), (1.2, -2 / 7)]; E = 0.5
SCORED = [(12, 0, 'tt1'), (16, 1, 'tt1'), (12, 1, 'tt1'), (16, 1, 'conf1'), (12, 1, 'conf1')]
READ = [(16, 2, 'tt1'), (16, 2, 'conf1')]


def f(F): return sum(c * F[str(m)] for m, c in PV)
def sym(o, c, g=lambda x: x): return 0.5 * (f(g(o[f'{c}_{E}'])) + f(g(o[f'{c}_{-E}']))) - f(g(o['0']))


def fit(rows, cols):
    y = np.array([r['D'] for r in rows]); s = np.array([r['sigma'] for r in rows]); X = np.array([[r['I'][c] for c in cols] for r in rows])
    w = 1 / s; beta, *_ = np.linalg.lstsq(X * w[:, None], y * w, rcond=None); res = (y - X @ beta) * w; ch = float(res @ res); dof = len(y) - len(cols)
    cov = np.linalg.inv((X * w[:, None]).T @ (X * w[:, None]))
    return dict(beta=dict(zip(cols, beta.tolist())), se=dict(zip(cols, np.sqrt(np.diag(cov)).tolist())), chi2=ch, dof=dof, p=float(chi2.sf(ch, dof)) if dof > 0 else None, pulls=res.tolist())


def score():
    R = [json.loads(p.read_text()) for p in sorted(REC.glob('*.json'))]; res = dict(points={}, gates={}, scores={}, readings={})
    g = [r for r in R if r['kind'] == 'gate'][0]['out']; geo = g['geo']
    cont = {(r['L'], r['n'], r['s']): r['out'] for r in R if r['kind'] == 'cont'}
    lat = [r for r in R if r['kind'] == 'lat']
    conv = []
    for L, n, c in SCORED + READ:
        rs = [r['out'] for r in lat if r['L'] == L and r['n'] == n]
        if not rs or (L, n, 13) not in cont: continue
        d = np.array([sym(o, c, lambda x: x['F']) for o in rs]); T13 = sym(cont[(L, n, 13)], c); T9 = sym(cont[(L, n, 9)], c)
        se = float(d.std(ddof=1) / np.sqrt(len(d))); sysc = abs(T13 - T9)
        I = {k: 0.5 * (geo[f'L{L}_n{n}_{c}'][str(E)][k] + geo[f'L{L}_n{n}_{c}'][str(-E)][k]) for k in ('I_R', 'I_R2', 'I_Ric2')}
        res['points'][f'L{L}_n{n}_{c}'] = dict(L=L, n=n, ch=c, k=2 * np.pi * n / L, ns=len(d), lat=float(d.mean()), se=se, sd=float(d.std(ddof=1)), T=T13, T9=T9,
                                               D=float(d.mean() - T13), sigma=float(np.hypot(se, sysc)), I=I)
        conv.append(sysc <= max(0.03 * abs(T13), 0.002))
    gauge = [r['out'] for r in R if r['kind'] == 'gauge']
    left = np.array([0.5 * sum(f(o[x]['F']) - f(o[x]['Fflat']) for x in ('0.3', '-0.3')) for o in gauge])
    inc = max([v.get('inc', 0) for r in lat for v in r['out'].values()] + [o[x]['inc'] for o in gauge for x in ('0.3', '-0.3')])
    P = res['points']; Dtt = P.get('L12_n1_tt1', {}).get('D')
    res['gates'] = dict(antiherm=g['antiherm'], curv_check=g['curv_check'], incomplete=inc, cont_conv=conv, gauge_mean=float(left.mean()), gauge_se=float(left.std(ddof=1) / np.sqrt(len(left))))
    res['scores']['G1'] = bool(g['antiherm'] <= 1e-12 and inc == 0 and all(conv) and g['curv_check'] <= 1e-5)
    res['scores']['G2'] = bool(Dtt is not None and abs(left.mean()) <= 0.1 * abs(Dtt))
    if all(f'L{L}_n{n}_{c}' in P for L, n, c in SCORED):
        k0 = P['L12_n0_tt1']; res['scores']['F1'] = bool(abs(k0['D']) <= 3 * k0['sigma'] and abs(k0['D']) <= 0.1 * abs(P['L16_n1_tt1']['D']))
        rows = [P[f'L{L}_n{n}_{c}'] for L, n, c in SCORED]
        f3 = fit(rows, ['I_R', 'I_R2', 'I_Ric2']); f1 = fit(rows, ['I_R'])
        res['fit3'] = f3; res['fit1'] = f1
        res['scores']['F2'] = bool(f3['p'] >= 0.01); res['scores']['F3'] = bool(f1['p'] < 0.01)
        # readings: n2 points vs fitted model; continuum Newton coefficient from the continuum TT at L16 n1
        b = f3['beta']; res['readings']['n2_pred'] = {k: dict(D=P[k]['D'], sigma=P[k]['sigma'], pred=sum(b[c] * P[k]['I'][c] for c in b)) for k in ('L16_n2_tt1', 'L16_n2_conf1') if k in P}
        kc = P['L16_n1_tt1']['T'] / P['L16_n1_tt1']['I']['I_R']; res['readings']['kappa_cont_est'] = kc; res['readings']['dkappa_over_kappa_cont'] = b['I_R'] / kc
        rows_all = rows + [P[k] for k in ('L16_n2_tt1', 'L16_n2_conf1') if k in P]; res['readings']['fit3_with_n2'] = fit(rows_all, ['I_R', 'I_R2', 'I_Ric2'])
    res['cpu_core_h'] = sum(r['cpu_s'] for r in R) / 3600
    OUT.mkdir(exist_ok=True); (OUT / 'EX-GC138_results.json').write_text(json.dumps(res, indent=1)); return res


if __name__ == '__main__':
    print(json.dumps(score(), indent=1))

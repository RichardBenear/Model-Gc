"""EX-GC140 scorer (rules frozen in spec/EX-GC140_plan.md, commit 073644f) -> results/EX-GC140/EX-GC140_results.json.
Adapted from exgc138_score.py. SE = sample standard error; the fit weights add the continuum cutoff 9 vs 13
difference in quadrature (as in EX-GC138)."""
import json
from pathlib import Path
import numpy as np
from scipy.stats import chi2
ROOT = Path(__file__).resolve().parents[1]; OUT = ROOT / 'results/EX-GC140'; REC = OUT / 'records'
PV = [(0.3, 1.0), (0.6, -2.0), (0.9, 9 / 7), (1.2, -2 / 7)]; E = 0.5; MS = ('0.3', '0.6', '0.9', '1.2')
SCORED = [(12, 0, 'tt1'), (16, 1, 'tt1'), (12, 1, 'tt1'), (16, 1, 'conf1'), (12, 1, 'conf1')]
PLANNED = {(12, 0): 40, (12, 1): 80, (16, 1): 60}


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
    lat = [r for r in R if r['kind'] == 'lat']; conv = []; lost = {}
    for (L, n), npl in PLANNED.items():
        rr = [r for r in lat if r['L'] == L and r['n'] == n]
        bad = [r for r in rr if 'error' in r or any(v.get('inc', 0) for v in r['out'].values())]
        lost[f'L{L}_n{n}'] = dict(done=len(rr), planned=npl, failed_or_incomplete=len(bad), frac=len(bad) / max(len(rr), 1))
    for L, n, c in SCORED:
        rs = [r['out'] for r in lat if r['L'] == L and r['n'] == n and 'error' not in r and not any(v.get('inc', 0) for v in r['out'].values())]
        d = np.array([sym(o, c, lambda x: x['F']) for o in rs]); T13 = sym(cont[(L, n, 13)], c); T9 = sym(cont[(L, n, 9)], c)
        se = float(d.std(ddof=1) / np.sqrt(len(d))); sysc = abs(T13 - T9)
        I = {k: 0.5 * (geo[f'L{L}_n{n}_{c}'][str(E)][k] + geo[f'L{L}_n{n}_{c}'][str(-E)][k]) for k in ('I_R', 'I_R2', 'I_Ric2')}
        res['points'][f'L{L}_n{n}_{c}'] = dict(L=L, n=n, ch=c, k=2 * np.pi * n / L, ns=len(d), lat=float(d.mean()), se=se, sd=float(d.std(ddof=1)), T=T13, T9=T9,
                                               D=float(d.mean() - T13), sigma=float(np.hypot(se, sysc)), ratio=float(d.mean() / T13), I=I)
        conv.append(sysc <= max(0.03 * abs(T13), 0.002))
    gl = []
    for r in R:
        if r['kind'] in ('gauge', 'gaugez'):
            for x in (str(E), str(-E)): gl.append(max(abs(r['out'][x]['F'][m] - r['out'][x]['Fflat'][m]) for m in MS))
    res_geo = max(v.get('res', 0) for r in lat for v in r['out'].values())
    drop = {f'L{L}_n{n}': float(np.mean([max(v.get('dropped', 0) for v in r['out'].values()) for r in lat if r['L'] == L and r['n'] == n])) for (L, n) in PLANNED}
    P = res['points']
    res['gates'] = dict(antiherm=g['antiherm'], curv_check=g['curv_check'], cont_conv=conv, lost=lost, geo_res_max=res_geo, gauge_max=max(gl), gauge_all=gl, dropped_mean=drop)
    res['scores']['G1'] = bool(g['antiherm'] <= 1e-12 and g['curv_check'] <= 1e-5 and all(conv) and res_geo <= 1e-8 and all(v['frac'] <= 0.05 for v in lost.values()))
    res['scores']['G2'] = bool(max(gl) <= 1e-5)
    k0 = P['L12_n0_tt1']; res['scores']['F1'] = bool(abs(k0['D']) <= 3 * k0['se'])
    rows = [P[f'L{L}_n{n}_{c}'] for L, n, c in SCORED]
    f3 = fit(rows, ['I_R', 'I_R2', 'I_Ric2']); f1 = fit(rows, ['I_R']); res['fit3'] = f3; res['fit1_reading'] = f1
    res['scores']['F2'] = bool(f3['p'] >= 0.01)
    res['scores']['F3'] = bool(P['L12_n1_conf1']['lat'] >= 3 * P['L12_n1_conf1']['se'] and P['L16_n1_conf1']['lat'] >= 3 * P['L16_n1_conf1']['se']
                               and P['L12_n1_tt1']['lat'] <= -2 * P['L12_n1_tt1']['se'])
    for k in ('L12_n1_tt1', 'L16_n1_tt1'):
        res['readings'][f'newton_{k}'] = dict(lat_over_IR=P[k]['lat'] / P[k]['I']['I_R'], cont_over_IR=P[k]['T'] / P[k]['I']['I_R'])
    kc = P['L16_n1_tt1']['T'] / P['L16_n1_tt1']['I']['I_R']; res['readings']['dkappa_over_kappa_cont'] = f3['beta']['I_R'] / kc
    res['cpu_core_h'] = sum(r['cpu_s'] for r in R) / 3600; res['platform'] = R[0]['meta']
    (OUT / 'EX-GC140_results.json').write_text(json.dumps(res, indent=1)); return res


if __name__ == '__main__':
    r = score()
    print(json.dumps({k: r[k] for k in ('scores', 'cpu_core_h', 'platform')}, indent=1))
    g = dict(r['gates']); g.pop('gauge_all'); print(json.dumps(g, indent=1))
    for k, p in r['points'].items(): print(k, p['ns'], 'lat %.4f +- %.4f (sd %.3f)  T %.4f (T9 %.4f)  D %.4f  ratio %.2f' % (p['lat'], p['se'], p['sd'], p['T'], p['T9'], p['D'], p['ratio']), {a: round(b, 2) for a, b in p['I'].items()})
    print('fit3', json.dumps(r['fit3'])); print('fit1', json.dumps(r['fit1_reading'])); print(json.dumps(r['readings'], indent=1))

"""EX-GC196 scoring against the frozen forecasts (LOG row + amendment 1)."""
import json
from pathlib import Path
import numpy as np
D = Path('results/EX-GC196')
def load(arm): return {N: (lambda f: (f['d'].astype(float), json.loads(str(f['meta']))))(np.load(D / f'{arm}_N{N}.npz')) for N in (500, 1000, 2000, 4000) if (D / f'{arm}_N{N}.npz').exists()}
def est(d, m):
    T = -np.pi * m['n'] ** 2 * m['eps'] ** 2 / 12; y, X = d[:, 0], d[:, 1:]; b = np.linalg.lstsq(X - X.mean(0), y - y.mean(), rcond=None)[0]; r = y - X @ b; S = len(y)
    return dict(N=m['N'], S=S, target=T, c=r.mean() / T, se=r.std(ddof=8) / S ** .5 / abs(T), c_raw=y.mean() / T, se_raw=y.std(ddof=1) / S ** .5 / abs(T), meanX_over_se=(X.mean(0) / X.std(0) * S ** .5).tolist(), meanX=X.mean(0).tolist(), b=b.tolist())
def extrap(E):
    x = np.array([1 / e['N'] for e in E]); c = np.array([e['c'] for e in E]); s = np.array([e['se'] for e in E]); A = np.stack([np.ones_like(x), x], 1) / s[:, None]; C = np.linalg.inv(A.T @ A); p = C @ A.T @ (c / s)
    return dict(c_inf=p[0], se=C[0, 0] ** .5, slope=p[1], slope_se=C[1, 1] ** .5, chi2=float(((A @ p - c / s) ** 2).sum()), dof=len(x) - 2)
def main():
    R = {a: [est(*v) for v in load(a).values()] for a in ('R1', 'R2', 'R3', 'R4')}; X = {a: extrap(R[a]) for a in ('R1', 'R2', 'R4')}; r1, r2, r4 = X['R1'], X['R2'], X['R4']; z = lambda a, b=0.: a / np.hypot(b, 0)
    e2, e4 = R['R1'][2], R['R1'][3]; al = R['R1'] + R['R2'] + R['R3']; w = np.array([1 / e['se_raw'] ** 2 for e in al]); w /= w.sum(); raw = sum(w * [e['c_raw'] for e in al]); sraw = (w ** 2 @ np.array([e['se_raw'] ** 2 for e in al])) ** .5; red = sum(w * [e['c'] for e in al]); sred = (w ** 2 @ np.array([e['se'] ** 2 for e in al])) ** .5
    mx = max(abs(v) for e in R['R3'] for v in e['meanX_over_se'])
    V = dict(A1=dict(c=r1['c_inf'], se=r1['se'], z_from_0=r1['c_inf'] / r1['se'], z_from_1=(r1['c_inf'] - 1) / r1['se'], ok=bool(r1['c_inf'] > 3 * r1['se'] and abs(r1['c_inf'] - 1) < 3 * r1['se'])),
             A2=dict(c2000=e2['c'], c4000=e4['c'], z=(e2['c'] - e4['c']) / np.hypot(e2['se'], e4['se'])), A3=dict(raw=raw, se_raw=sraw, reduced=red, se_reduced=sred, z=(raw - red) / sraw, raw_z_from_0=raw / sraw, max_meanX_z_R3=mx),
             A4=dict(c=r2['c_inf'], se=r2['se'], z=(r2['c_inf'] - r1['c_inf']) / np.hypot(r1['se'], r2['se'])), A5=dict(c=r4['c_inf'], se=r4['se'], z_from_1=(r4['c_inf'] - 1) / r4['se']))
    V['A2']['ok'] = bool(abs(V['A2']['z']) < 3); V['A3']['ok'] = bool(abs(V['A3']['z']) < 3 and mx < 4); V['A4']['ok'] = bool(abs(V['A4']['z']) < 3); V['A5']['ok'] = bool(abs(V['A5']['z_from_1']) > 3)
    cpu = sum(m['cpu_s'] for a in R for _, m in load(a).values()) / 3600
    for a in R:
        for e in R[a]: print(a, e['N'], e['S'], 'c %.3f +- %.3f  raw %.2f +- %.2f' % (e['c'], e['se'], e['c_raw'], e['se_raw']), 'meanX z', np.round(e['meanX_over_se'], 1))
        if a in X: print('   ->', {k: round(float(v), 4) for k, v in X[a].items()})
    for k, v in V.items(): print(k, {i: (round(float(j), 3) if not isinstance(j, bool) else j) for i, j in v.items()})
    print('core-h', cpu); (D / 'EX-GC196_score.json').write_text(json.dumps(dict(arms=R, extrapolated=X, verdicts=V, core_h=cpu), indent=1))
if __name__ == '__main__': main()

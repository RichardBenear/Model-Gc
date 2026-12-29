"""EX-GC235 scoring against the frozen LOG forecasts P1-P4."""
import glob, json, os, numpy as np
D = os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', 'results', 'EX-GC235')
M = (0.2, 0.5, 1.0)
def fit(recs, y):
    X = np.array([[a, b, k, 1.0] for r in recs for a, b, k in zip(r['N3'], r['N0'], r['K'])])
    return np.linalg.lstsq(X, np.concatenate([y(r) for r in recs]), rcond=None)[0]
def jk(recs, y):
    f = fit(recs, y); n = len(recs); lo = np.array([fit(recs[:i]+recs[i+1:], y) for i in range(n)])
    return f, np.sqrt((n-1)/n*((lo-lo.mean(0))**2).sum(0))
out = {}; idmax = 0
for k0 in (0, 4):
    recs = [json.load(open(f)) for f in sorted(glob.glob(f'{D}/rec_k{k0}_r*.json'))]
    o = {}
    for j, m in enumerate(M):
        L = lambda r: np.array(r['L'])[:, j, :]
        idmax = max(idmax, max(abs(L(r)[:, 1]+L(r)[:, 3]-L(r)[:, 0]-L(r)[:, 2]).max() for r in recs))
        for name, y in [('fermion', lambda r: L(r)[:, 1]+L(r)[:, 3]), ('scalar_pair', lambda r: -L(r)[:, 0]), ('balanced', lambda r: L(r)[:, 2])]:
            c, se = jk(recs, y)
            o[f'{name}_m{m}'] = dict(c0=[c[1], se[1]], cK=[c[2], se[2]])
    o['N0_mean'] = float(np.mean([x for r in recs for x in r['N0']])); o['N0_sd'] = float(np.std([x for r in recs for x in r['N0']]))
    out[f'k0_{k0}'] = o
b = lambda k, m: out[f'k0_{k}'][f'balanced_m{m}']['c0']
P1 = idmax < 1e-8
P2 = all(abs(b(k, m)[0]/b(k, m)[1]) >= 3 and abs(b(k, m)[0]) < 1 for k in (0, 4) for m in M)
P3 = all((max(b(k, m)[0] for m in M) - min(b(k, m)[0] for m in M)) < 0.3*abs(np.mean([b(k, m)[0] for m in M])) for k in (0, 4))
P4 = all(abs(b(0, m)[0]-b(4, m)[0]) < 2*np.hypot(b(0, m)[1], b(4, m)[1]) for m in M)
out['score'] = dict(identity_max=idmax, P1=bool(P1), P2=bool(P2), P3=bool(P3), P4=bool(P4))
json.dump(out, open(f'{D}/EX-GC235_score.json', 'w'), indent=1, default=float)
for k in (0, 4):
    print('k0', k, 'N0 %.0f sd %.1f' % (out[f'k0_{k}']['N0_mean'], out[f'k0_{k}']['N0_sd']))
    for nm in ('fermion', 'scalar_pair', 'balanced'):
        print('  %-12s' % nm, ' '.join('m%.1f c0 %+.3f(%.3f) cK %+.4f(%.4f)' % (m, *out[f'k0_{k}'][f'{nm}_m{m}']['c0'], *out[f'k0_{k}'][f'{nm}_m{m}']['cK']) for m in M))
print(out['score'])

"""EX-GC234 (EXPLORATORY; CVM, our construction): re-analysis of the EX-GC122 Stage 2 records for ONE unpaired
Kahler-Dirac fermion (no Pauli-Villars partners) on 2+1 equal-sided CDT. Seconds of compute, no new configurations.

For each stored configuration the record holds F(m) = ln det(m^2+L1) + ln det(m^2+L3) at m = 0.2, 0.5, 1.0.
Regression F = c3 N3 + c0 N0 + cK K + const (as the GC122 calibration), replica jackknife, per arm.
On an equal-sided 3D triangulation the Regge (Einstein) action is a combination of N0 and N3 only
(N1 = N0 + N3, N2 = 2 N3), so c0 is the fermion's induced shift of k0 (the bare 1/G coupling).
Rescaling check: det(s(L + m^2)) = s^n det(L + m^2), so changing the operator's normalisation (cell units)
by s shifts c0 by exactly ln s (L1 has one extra mode per vertex at fixed N3) and leaves cK unchanged.
"""
import glob, json, os, numpy as np
D = os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', 'results')
def fit(recs, y):
    X = np.array([[a, b, k, 1.0] for r in recs for a, b, k in zip(r['ferm']['N3'], r['ferm']['N0'], r['ferm']['K'])])
    Y = np.array([y(r, F) for r in recs for F in r['ferm']['F']])
    return np.linalg.lstsq(X, Y, rcond=None)[0]
def jk(recs, y):
    full = fit(recs, y); n = len(recs)
    lo = np.array([fit(recs[:i] + recs[i+1:], y) for i in range(n)])
    return full, np.sqrt((n-1)/n*((lo-lo.mean(0))**2).sum(0))
out = {}
for arm in ['E_M0', 'E_M1', 'R_M0', 'R_M1']:
    recs = [json.load(open(f)) for f in sorted(glob.glob(f'{D}/EX-GC122/stage2/run_{arm}_r*.json'))]
    m = recs[0]['masses']; w = recs[0]['weights']
    o = dict(k0=recs[0]['k0'], replicas=len(recs), samples=sum(len(r['ferm']['F']) for r in recs))
    for j in range(4):
        y = (lambda r, F, j=j: F[j]) if j < 3 else (lambda r, F: sum(a*b for a, b in zip(w, F)))
        c, se = jk(recs, y)
        o['m%.1f' % m[j] if j < 3 else 'PV_STr'] = dict(c0=[c[1], se[1]], cK=[c[2], se[2]], c3=[c[0], se[0]])
    # rescaling check on the fit: F -> F + n1*ln s with n1 = N0 + N3 (L1 modes) + N3 (L3 modes)
    s = 2.0
    c2, _ = jk(recs, lambda r, F: F[1])
    X = np.array([[a, b, k, 1.0] for r in recs for a, b, k in zip(r['ferm']['N3'], r['ferm']['N0'], r['ferm']['K'])])
    Y = np.array([F[1] + (b + 2*a)*np.log(s) for r in recs for a, b, F in zip(r['ferm']['N3'], r['ferm']['N0'], r['ferm']['F'])])
    c3 = np.linalg.lstsq(X, Y, rcond=None)[0]
    o['rescale_s2_m0.5'] = dict(dc0=c3[1]-c2[1], ln_s=np.log(s), dcK=c3[2]-c2[2])
    out[arm] = o
json.dump(out, open(f'{D}/EX-GC234/reanalysis.json', 'w'), indent=1, default=float)
for a, o in out.items():
    print(a, 'k0', o['k0'], ' '.join('%s c0 %+.3f(%.3f) cK %+.3f(%.3f)' % (k, *v['c0'], *v['cK']) for k, v in o.items() if isinstance(v, dict) and 'c0' in v), '| rescale', {k: round(v, 6) for k, v in o['rescale_s2_m0.5'].items()})

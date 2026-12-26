"""EX-GC201: does each single flavour's response in the EX-GC140 records fit ONE covariant action?  Five points; the two channels of a box share samples, so
their covariance is kept.  Models: Newton term only, or Newton + R^2 + Ric^2.  python src/exgc201_fit.py"""
import json
import numpy as np
from scipy.stats import chi2
from exgc201 import MS, REC, OUT, geo, data
NM = ('I_R', 'I_R2', 'I_Ric2'); PTS = [(12, 0, 'tt1'), (12, 1, 'tt1'), (12, 1, 'conf1'), (16, 1, 'tt1'), (16, 1, 'conf1')]; res = {}
X = np.array([[(geo[f'L{L}_n{n}_{c}']['0.5'][k] + geo[f'L{L}_n{n}_{c}']['-0.5'][k]) / 2 for k in NM] for L, n, c in PTS])
def fit(y, C, X):
    W = np.linalg.inv(C); cov = np.linalg.inv(X.T @ W @ X); b = cov @ X.T @ W @ y; r = y - X @ b; q = float(r @ W @ r); dof = len(y) - X.shape[1]
    return dict(b=b.tolist(), se=np.sqrt(np.diag(cov)).tolist(), chi2=q, dof=dof, p=float(chi2.sf(q, dof)))
for m in MS:
    D = [data(*P, m) for P in PTS]; y = np.array([d.mean() for d in D]); C = np.zeros((5, 5)); C[0, 0] = D[0].var(ddof=1) / len(D[0])
    for i in (1, 3): C[i:i + 2, i:i + 2] = np.cov(np.array([D[i], D[i + 1]])) / len(D[i])
    res[m] = dict(newton=fit(y, C, X[:, :1]), full=fit(y, C, X), conf_over_tt={L: float(y[i + 1] / X[i + 1, 0] / (y[i] / X[i, 0])) for i, L in ((1, 12), (3, 16))})
    # TT and conformal Newton coefficients fitted apart, and their difference
    S = np.zeros((5, 2)); S[[0, 1, 3], 0] = X[[0, 1, 3], 0]; S[[2, 4], 1] = X[[2, 4], 0]; res[m]['two_G'] = fit(y, C, S)
    print(m, 'Newton only %.4f +- %.4f p %.2f |' % (res[m]['newton']['b'][0], res[m]['newton']['se'][0], res[m]['newton']['p']), 'full', np.round(res[m]['full']['b'], 3), '+-', np.round(res[m]['full']['se'], 3), 'p %.2f |' % res[m]['full']['p'], 'two G', np.round(res[m]['two_G']['b'], 4), np.round(res[m]['two_G']['se'], 4), 'p %.2f' % res[m]['two_G']['p'], res[m]['conf_over_tt'])
(OUT / 'EX-GC201_fit.json').write_text(json.dumps(res, indent=1)); print(X)

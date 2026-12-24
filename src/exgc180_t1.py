"""EX-GC180 T1 (desk): where does the stationary geometry dominate the sum over geometries?
From GC132's committed TT kernel (construction A, design A: 3 spinor flavours mu,2mu,3mu + 3 PV partners, 4 tastes):
  a77 = TT k^2 stiffness = 1/(32 pi G)  (checked against the continuum Sakharov value N_taste STr m^2 ln m^2 / (192 pi^2))
  G, l_P = sqrt(G) in lattice spacings and in units of the lightest vacuum mass mu;
  Gaussian TT fluctuation of the metric smeared over a ball of radius R: <h^2>_R = 1/(16 pi^2 a77 R^2) = 2 G / (pi R^2);
  order-of-magnitude size of geometry-loop corrections relative to the matter-induced 1/G.
CVM, our construction.   python src/exgc180_t1.py -> results/EX-GC180/EX-GC180_T1.json"""
import sys, json
from pathlib import Path
sys.path.insert(0, 'src')
import numpy as np
import exgc132_score as S
out = {}
for s, L in ((1.0, 20), (0.5, 28)):
    a, b, g = S.coeffs(s, L); a77 = float(a[7, 7])
    W = S.weights(); M = np.array([m * s for m, _ in W]); c = np.array([w for _, w in W])
    stl = float(np.sum(c * M ** 2 * np.log(M ** 2))); mu = 0.1 * s
    cont = 4 * stl / (192 * np.pi ** 2)                       # continuum Sakharov, 4 tastes
    G = 1 / (32 * np.pi * a77); lP = np.sqrt(G)
    R = {f'{k}/mu': float(np.sqrt(2 / np.pi) * lP / (k / mu)) for k in (1, 3, 10, 30, 100)}
    loop = 2 * mu ** 2 / (4 * stl)                            # 2 graviton polarisations, cutoff ~ mu, vs matter N_t STr m^2 ln m^2
    out[f's={s}'] = dict(mu=mu, a77=a77, a77_over_continuum=a77 / cont, G=G, lP_spacings=float(lP), lP_times_mu=float(lP * mu),
                         lP_over_heaviest_compton=float(lP * 6 * mu), dh_rms_at_R=R, R_for_1pct_over_lP=float(np.sqrt(2 / np.pi) / 0.01),
                         geometry_loop_over_matter=float(loop))
o = Path('results/EX-GC180'); o.mkdir(parents=True, exist_ok=True)
(o / 'EX-GC180_T1.json').write_text(json.dumps(out, indent=1) + '\n'); print(json.dumps(out, indent=1))

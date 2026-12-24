"""EX-GC178 recompute: the twisted doublet built explicitly as D +- i mu gamma5 (two LU factorisations, no D^dag D),
compared with (1/2) ln det(D^dag D + mu^2) on one flat and one ripple block of the dev box. -> recompute.json"""
import os
for _k in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS"): os.environ[_k] = "1"
import sys, json
from pathlib import Path
ROOT = Path(__file__).resolve().parents[1]; sys.path.insert(0, str(ROOT / 'src'))
import numpy as np, scipy.sparse as sp
import exgc178 as T, exgc174x as Z
R, X, S6, L, Xp, cb = T.setup(); out = []
for ch, e in (('flat', 0.0), ('cos2', 0.01)):
    g = R.F.Geo(cb, Xp, X.mets(L)[ch](e)); R.set_bloch(g, S6.half_thetas(8)[1])
    for mu in (0.3, 0.6):
        D0 = Z.fermion(g, 0.0); G5 = sp.kron(sp.eye(g.N), sp.csr_matrix(Z.G5))
        a = 0.5 * (T.logdet(D0 + 1j * mu * G5) + T.logdet(D0 - 1j * mu * G5))
        b = T.doublets(g, mu)[1]
        out.append(dict(metric=ch, mu=mu, explicit=a, squared=b, rel=abs(a - b) / abs(b))); print(out[-1], flush=True)
(ROOT / 'results/EX-GC178/recompute.json').write_text(json.dumps(out, indent=1) + '\n')

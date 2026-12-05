"""EX-GC111 separate recompute (shares only raw records with the scorer). Weights from STr 1 = STr M^2 = 0 solved
afresh; tensor kernels contracted explicitly from the invariant probes (Pi_xx, Pi_xx+yy, Pi_xy) via
K(e) = J (2X - Y/2) + (1 - J) Z/2 with J = sum_i e_ii^2 (Codex's GC109 reconstruction) instead of exgc104.from_inv.
-> EX-GC111_recompute.json. Our construction; not LaViolette's Model G and not Chain Theory."""
import json, math, sys
from pathlib import Path
import numpy as np
sys.path.insert(0, str(Path(__file__).resolve().parent))
from exgc104 import tt_basis, DIRS
ROOT = Path(__file__).resolve().parents[1]; OUT = ROOT / 'results/EX-GC111'
recs = [json.loads(p.read_text()) for p in (OUT / 'records').glob('*.json')]
mu = 0.05; ms = (mu, 3 * mu, math.sqrt(5) * mu); nb = -(ms[0] ** 2 + ms[1] ** 2) / ms[2] ** 2; W = (1.0, 1.0, nb); q = 0.02


def K(X, Y, Z, e):
    e = np.asarray(e); J = float(np.sum(np.diag(e) ** 2) / np.sum(e ** 2)); return J * (2 * X - Y / 2) + (1 - J) * Z / 2


out = {}
for L in (24, 28):
    rs = [next(r for r in recs if abs(r['m'] - m) < 1e-9 and r['L'] == L) for m in ms]
    S = lambda g: sum(w * g(r) for w, r in zip(W, rs))
    X, Y, Z = (S(lambda r, k=k: r['tim'][k]['Pi'] - r['uni'][k]['Pi']) / q ** 2 for k in ('xx', 'xxyy', 'xy'))
    U = {k: S(lambda r, k=k: r['uni'][k]['Pi']) for k in ('xx', 'xxyy', 'xy')}
    row = {}
    for dn, t in (('111', 'x'), ('110', 'p'), ('110', 'x')):
        e = tt_basis(DIRS[dn], 4)[t]; kt = K(X, Y, Z, e)
        ks = (S(lambda r: r['spa'][f'{dn}_{t}']['Pi']) - K(U['xx'], U['xxyy'], U['xy'], e)) / q ** 2
        row[f'{dn}_{t}'] = dict(K_t=kt, K_s=ks, speed=math.sqrt(ks / kt))
    B = tt_basis(DIRS['100'], 4); row['Kplus'] = K(X, Y, Z, B['p']); row['Kx'] = K(X, Y, Z, B['x'])
    row['K_N'] = S(lambda r: r['lapse']['x']['Pi'] - r['lapse']['uni']['Pi']) / q ** 2; row['oneG'] = 2 * row['Kplus'] / row['K_N']
    out[L] = row
(OUT / 'EX-GC111_recompute.json').write_text(json.dumps(out, indent=1) + '\n'); print(json.dumps(out, indent=1))

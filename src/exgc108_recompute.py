"""EX-GC108 recompute (separate analysis path from raw records): explicit supertrace sums and explicit TT contractions
(no from_inv), speeds at every grid, power-law fit of |c - 1| vs mu, one-G ratio at every grid.
-> results/EX-GC108/EX-GC108_recompute.json. Our construction; not LaViolette's Model G and not Chain Theory."""
import json
from pathlib import Path
import numpy as np
ROOT = Path(__file__).resolve().parents[1]; OUT = ROOT / 'results/EX-GC108'; Q = 0.02
R = {(round(r['m'], 6), r['L']): r for r in (json.loads(p.read_text()) for p in (OUT / 'records').glob('*.json'))}
FL = ((1.0, 1), (3.0, 1), (5 ** 0.5, -2))
s3 = 3 ** -0.5; s2 = 2 ** -0.5
def tt(n):  # explicit TT pair for direction n, matching exgc104.tt_basis construction
    n = np.array(n, float); n /= np.linalg.norm(n); a = np.array([0, 0, 1.0]) if abs(n[2]) < 0.9 else np.array([1.0, 0, 0])
    u = np.cross(n, a); u /= np.linalg.norm(u); v = np.cross(n, u)
    return dict(p=(np.outer(u, u) - np.outer(v, v)) / 2 ** .5, x=(np.outer(u, v) + np.outer(v, u)) / 2 ** .5)
def quad(Qd, e):  # sum_ij e_ij e_ij-weighted cubic quadratic form, written out explicitly
    a = Qd['xx']; b = (Qd['xxyy'] - 2 * a) / 2; c = Qd['xy'] / 2
    return a * sum(e[i, i] ** 2 for i in range(3)) + b * sum(e[i, i] * e[j, j] for i in range(3) for j in range(3) if i != j) + c * sum(e[i, j] ** 2 for i in range(3) for j in range(3) if i != j)
out = {}
for L in (12, 16, 20):
    for mu in (0.4, 0.2, 0.1):
        keys = [(round(f * mu, 6), L) for f, _ in FL]
        if not all(k in R for k in keys): continue
        rs = [R[k] for k in keys]; w = [x for _, x in FL]
        st = lambda g: sum(wi * g(r) for wi, r in zip(w, rs))
        Qt = {k: st(lambda r: r['tim'][k]['Pi'] - r['uni'][k]['Pi']) / Q ** 2 for k in ('xx', 'xxyy', 'xy')}
        sp = {}
        for ch, n in (('111_x', (1, 1, 1)), ('110_p', (1, 1, 0)), ('110_x', (1, 1, 0))):
            e = tt(n)[ch[-1]]; Kt = quad(Qt, e)
            Ks = st(lambda r: r['spa'][ch]['Pi'] - quad({k: r['uni'][k]['Pi'] for k in Qt}, e)) / Q ** 2
            sp[ch] = float(np.sqrt(Ks / Kt))
        KN = st(lambda r: r['lapse']['x']['Pi'] - r['lapse']['uni']['Pi']) / Q ** 2
        out[f'L{L}_mu{mu}'] = dict(speeds=sp, one_G=float(2 * quad(Qt, tt((1, 0, 0))['p']) / KN), K_N=KN)
dev = {ch: [abs(out[f'L16_mu{mu}']['speeds'][ch] - 1) for mu in (0.4, 0.2, 0.1)] for ch in ('111_x', '110_p', '110_x')}
out['power_law_dev_vs_mu'] = {ch: float(np.polyfit(np.log([0.4, 0.2, 0.1]), np.log(d), 1)[0]) for ch, d in dev.items()}
(OUT / 'EX-GC108_recompute.json').write_text(json.dumps(out, indent=1) + '\n'); print(json.dumps(out, indent=1))

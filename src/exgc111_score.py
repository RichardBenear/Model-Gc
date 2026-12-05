"""EX-GC111 scorer (frozen predictions in spec/EX-GC111_plan.md) -> results/EX-GC111/EX-GC111_results.json.
Combination as exgc109_score.coeffs. Our construction; not LaViolette's Model G and not Chain Theory."""
import json, sys
from pathlib import Path
import numpy as np
sys.path.insert(0, str(Path(__file__).resolve().parent))
from exgc104 import tt_basis, from_inv, DIRS
from exgc108 import SPATIAL
ROOT = Path(__file__).resolve().parents[1]; OUT = ROOT / 'results/EX-GC111'
SPEC_A = ((1.0, +1), (3.0, +1), (np.sqrt(5.0), -2)); INVK = ('xx', 'xxyy', 'xy'); Q = 0.02


def load(d):
    R = {}
    for p in d.glob('*.json'):
        r = json.loads(p.read_text()); R[(round(r['m'], 6), r['L'], round(r.get('a', 0.8), 6))] = r
    return R


R = load(OUT / 'records'); R108 = load(ROOT / 'results/EX-GC108/records')


def coeffs(RR, mu, L, a):
    rs = [RR[(round(f * mu, 6), L, a)] for f, _ in SPEC_A]; ws = [w for _, w in SPEC_A]; st = lambda g: sum(w * g(r) for w, r in zip(ws, rs))
    Qt = {k: st(lambda r: r['tim'][k]['Pi'] - r['uni'][k]['Pi']) / Q ** 2 for k in INVK}; out = {}
    for dn, t in SPATIAL:
        e = tt_basis(DIRS[dn], 4)[t]; kt = from_inv(Qt, e, e)
        ks = st(lambda r: r['spa'][f'{dn}_{t}']['Pi'] - from_inv({k: r['uni'][k]['Pi'] for k in INVK}, e, e)) / Q ** 2
        out[f'{dn}_{t}'] = dict(K_t=kt, K_s=ks, speed=float(np.sqrt(ks / kt)) if ks > 0 and kt > 0 else None)
    B = tt_basis(DIRS['100'], 4); out['axial'] = {t: from_inv(Qt, B[t], B[t]) for t in ('p', 'x')}
    out['uniform_xy'] = st(lambda r: r['uni']['xy']['Pi'])
    out['K_N'] = st(lambda r: r['lapse']['x']['Pi'] - r['lapse']['uni']['Pi']) / Q ** 2
    out['oneG'] = 2 * out['axial']['p'] / out['K_N']
    out['imag'] = max(max(max(v['imag'] for v in r[s].values()) for s in ('uni', 'tim', 'spa')) for r in rs)
    return out


flat = lambda c: [c[f'{a}_{b}'][x] for a, b in SPATIAL for x in ('K_t', 'K_s')] + [c['axial']['p'], c['axial']['x'], c['K_N']]
dev = lambda c: {f'{a}_{b}': abs(c[f'{a}_{b}']['speed'] - 1) for a, b in SPATIAL}
C = {L: coeffs(R, 0.05, L, 0.9) for L in (24, 28)}; c1 = coeffs(R108, 0.1, 20, 0.8); c = C[28]
# S1(a): lapse vs GC110 records
s1a = 0.0
for p in (ROOT / 'results/EX-GC110/records').glob('*_a0.9_q0.02.json'):
    g = json.loads(p.read_text()); k = (round(g['m'], 6), g['L'], 0.9)
    if k in R:
        for part in ('x', 'uni'): s1a = max(s1a, abs(R[k]['lapse'][part]['Pi'] / g[part]['Pi'] - 1))
S1 = dict(a=s1a, coeff_24_28=max(abs(x / y - 1) for x, y in zip(flat(C[28]), flat(C[24]))),
          speed_24_28=max(abs(C[28][k]['speed'] / C[24][k]['speed'] - 1) for k in dev(c)), imag=max(C[24]['imag'], C[28]['imag']))
S1['pass'] = bool(S1['a'] <= 1e-12 and S1['coeff_24_28'] <= 0.005 and S1['speed_24_28'] <= 0.002 and S1['imag'] <= 1e-12)
P1 = dict(min=min(flat(c))); P1['pass'] = bool(P1['min'] > 0)
P2 = dict(dev=dev(c), dev_mu01=dev(c1)); P2['pass'] = bool(P1['pass'] and all(P2['dev'][k] <= 0.012 and P2['dev'][k] < P2['dev_mu01'][k] for k in P2['dev']))
P3 = dict(oneG=c['oneG'], oneG_mu01=c1['oneG'], within_GR_band=bool(abs(c['oneG'] - 0.25) <= 0.025)); P3['pass'] = bool(P1['pass'] and 0.2405 <= c['oneG'] <= 0.2485)
sc = dict(Kplus=(c['axial']['p'] / 0.05 ** 2, c1['axial']['p'] / 0.1 ** 2), K_N=(c['K_N'] / 0.05 ** 2, c1['K_N'] / 0.1 ** 2))
P4 = dict(scaled=sc, rel={k: v[0] / v[1] - 1 for k, v in sc.items()}); P4['pass'] = bool(P1['pass'] and all(abs(v) <= 0.03 for v in P4['rel'].values()))
# reported: exponents of |c-1| over mu = 0.4..0.05 (GC108 L = 16 for 0.4, 0.2; L = 20 for 0.1; here L = 28)
hist = {0.4: coeffs(R108, 0.4, 16, 0.8), 0.2: coeffs(R108, 0.2, 16, 0.8), 0.1: c1, 0.05: c}
expo = {k: float(np.polyfit(np.log(list(hist)), np.log([abs(h[k]['speed'] - 1) for h in hist.values()]), 1)[0]) for k in dev(c)}
out = dict(S1=S1, P1=P1, P2=P2, P3=P3, P4=P4, exponents=expo, pol_ratio=c['axial']['x'] / c['axial']['p'], C=C, mu01_L20=c1,
           cpu_h=sum(json.loads(p.read_text())['cpu_s'] for p in (OUT / 'records').glob('*.json')) / 3600)
(OUT / 'EX-GC111_results.json').write_text(json.dumps(out, indent=1, default=float) + '\n')
for k in ('S1', 'P1', 'P2', 'P3', 'P4'): print(k, 'pass' if out[k]['pass'] else 'FAIL', json.dumps({a: b for a, b in out[k].items() if a != 'pass'}, default=float))
for L, cc in C.items(): print('L', L, {k: round(cc[k]['speed'], 5) for k in dev(cc)}, 'axial', {t: '%.4e' % v for t, v in cc['axial'].items()}, 'KN %.4e' % cc['K_N'], 'oneG %.4f' % cc['oneG'], 'U %.2e' % cc['uniform_xy'])
print('expo', expo, 'pol', out['pol_ratio'], 'cpu_h', out['cpu_h'])

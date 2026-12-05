"""EX-GC109 scoring (plan S1, Q1-Q6) -> results/EX-GC109/EX-GC109_results.json. Uses GC108 L = 16 records for
spectrum A at mu = 0.4, 0.2, 0.1. Our construction; not LaViolette's Model G and not Chain Theory."""
import json, sys
from pathlib import Path
import numpy as np
sys.path.insert(0, str(Path(__file__).resolve().parent))
from exgc104 import tt_basis, from_inv, DIRS
from exgc108 import SPATIAL, SMOOTH_SP
from exgc109 import SPEC
ROOT = Path(__file__).resolve().parents[1]; OUT = ROOT / 'results/EX-GC109'
R = {}
for d in (ROOT / 'results/EX-GC108/records', OUT / 'records'):
    for p in d.glob('*.json'):
        r = json.loads(p.read_text()); k = (round(r['m'], 6), r['L'], round(r.get('q', 0.02), 6))
        if k not in R or 's_tim' in r: R[k] = r          # a smooth record also carries every centre quantity
INVK = ('xx', 'xxyy', 'xy')


def coeffs(spec, mu, L, q=0.02, smooth=False):
    keys = [(round(f * mu, 6), L, round(q, 6)) for f, _ in SPEC[spec]]
    if not all(k in R for k in keys): return None
    rs = [R[k] for k in keys]; ws = [w for _, w in SPEC[spec]]; st = lambda g: sum(w * g(r) for w, r in zip(ws, rs))
    tk, sk = ('s_tim', 's_spa') if smooth else ('tim', 'spa')
    Qt = {k: st(lambda r: r[tk][k]['Pi'] - r['uni'][k]['Pi']) / q ** 2 for k in INVK}
    out = {}
    for dn, t in (SMOOTH_SP if smooth else SPATIAL):
        e = tt_basis(DIRS[dn], 4)[t]; kt = from_inv(Qt, e, e)
        ks = st(lambda r: r[sk][f'{dn}_{t}']['Pi'] - from_inv({k: r['uni'][k]['Pi'] for k in INVK}, e, e)) / q ** 2
        out[f'{dn}_{t}'] = dict(K_t=kt, K_s=ks, speed=float(np.sqrt(ks / kt)) if ks > 0 and kt > 0 else None)
    B = tt_basis(DIRS['100'], 4); out['axial'] = {t: from_inv(Qt, B[t], B[t]) for t in ('p', 'x')}
    out['uniform_xy'] = st(lambda r: r['uni']['xy']['Pi'])
    if not smooth:
        out['K_N'] = st(lambda r: r['lapse']['x']['Pi'] - r['lapse']['uni']['Pi']) / q ** 2
        out['oneG'] = 2 * out['axial']['p'] / out['K_N']
        out['imag'] = max(max(v['imag'] for v in r['uni'].values()) for r in rs)
    return out


flat = lambda c: [c[f'{a}_{b}'][x] for a, b in SPATIAL for x in ('K_t', 'K_s')] + [c['axial']['p'], c['axial']['x'], c['K_N']]
dev = lambda c: {f'{a}_{b}': abs(c[f'{a}_{b}']['speed'] - 1) for a, b in SPATIAL}
A = {L: coeffs('A', 0.05, L) for L in (16, 20, 24)}; A_s = coeffs('A', 0.05, 20, smooth=True); A_q = coeffs('A', 0.05, 20, q=0.01)
Ahist = {f'{mu:g}': coeffs('A', mu, 16) for mu in (0.4, 0.2, 0.1)}
Bc = {f'{mu:g}': coeffs('B', mu, L) for mu, L in ((0.2, 16), (0.1, 16), (0.05, 20))}
S1 = dict(coeff_20_24=max(abs(x / y - 1) for x, y in zip(flat(A[24]), flat(A[20]))),
          speed_20_24=max(abs(A[24][f'{a}_{b}']['speed'] / A[20][f'{a}_{b}']['speed'] - 1) for a, b in SPATIAL), imag=A[24]['imag'])
S1['pass'] = bool(S1['coeff_20_24'] <= 0.01 and S1['speed_20_24'] <= 0.003 and S1['imag'] <= 1e-12)
Q1 = dict(A=min(flat(A[24])), B={k: min(flat(v)) for k, v in Bc.items()}); Q1['pass'] = bool(Q1['A'] > 0 and all(v > 0 for v in Q1['B'].values()))
Q2 = dict(dev=dev(A[24])); Q2['pass'] = bool(Q1['pass'] and max(Q2['dev'].values()) <= 0.012)
Q3 = dict(oneG=A[24]['oneG']); Q3['pass'] = bool(Q1['pass'] and 0.246 <= Q3['oneG'] <= 0.256)
c1, c0 = Ahist['0.1'], A[24]
Q4 = dict(Kplus=abs((c0['axial']['p'] / 0.05 ** 2) / (c1['axial']['p'] / 0.1 ** 2) - 1), K_N=abs((c0['K_N'] / 0.05 ** 2) / (c1['K_N'] / 0.1 ** 2) - 1))
Q4['pass'] = bool(Q1['pass'] and Q4['Kplus'] <= 0.05 and Q4['K_N'] <= 0.05)
b5 = Bc['0.05']; Q5 = dict(devB=dev(b5), oneG_B=b5['oneG'], oneG_A20=A[20]['oneG'], KN_ratio=A[20]['K_N'] / b5['K_N'], KN_ratio_cont=3.680642 / 0.963724)
Q5['pass'] = bool(Q1['pass'] and max(Q5['devB'].values()) <= 0.012 and abs(Q5['oneG_B'] - Q5['oneG_A20']) <= 0.02 and abs(Q5['KN_ratio'] / Q5['KN_ratio_cont'] - 1) <= 0.25)
Q6 = {f'{a}_{b}': dict(smooth=A_s[f'{a}_{b}']['speed'], centre=A[20][f'{a}_{b}']['speed'], K_t=A_s[f'{a}_{b}']['K_t'], K_s=A_s[f'{a}_{b}']['K_s']) for a, b in SMOOTH_SP}
for v in Q6.values(): v['rel'] = (v['smooth'] / v['centre'] - 1) if v['smooth'] else None
Q6['pass'] = bool(all(v['K_t'] > 0 and v['K_s'] > 0 and v['rel'] is not None and abs(v['rel']) <= 0.01 for v in Q6.values() if isinstance(v, dict)))
qsens = {f'{a}_{b}': A_q[f'{a}_{b}']['speed'] / A[20][f'{a}_{b}']['speed'] - 1 for a, b in SPATIAL} | dict(oneG=A_q['oneG'] / A[20]['oneG'] - 1)
expo = {}
for spec, hist in (('A', {**Ahist, '0.05': A[24]}), ('B', Bc)):
    mus = sorted(float(k) for k in hist); expo[spec] = {ch: float(np.polyfit(np.log(mus), np.log([abs(hist[f'{m:g}'][ch]['speed'] - 1) for m in mus]), 1)[0]) for ch in dev(A[24])}
out = dict(S1=S1, Q1=Q1, Q2=Q2, Q3=Q3, Q4=Q4, Q5=Q5, Q6=Q6, q_sensitivity=qsens, exponents=expo, A=A, A_smooth=A_s, A_q01=A_q, A_hist=Ahist, B=Bc,
           cpu_h=sum(json.loads(p.read_text())['cpu_s'] for p in (OUT / 'records').glob('*.json')) / 3600)
(OUT / 'EX-GC109_results.json').write_text(json.dumps(out, indent=1, default=str) + '\n')
for k in ('S1', 'Q1', 'Q2', 'Q3', 'Q4', 'Q5', 'Q6'): print(k, 'pass' if out[k]['pass'] else 'FAIL', json.dumps({a: b for a, b in out[k].items() if a != 'pass'}, default=str))
print('qsens', qsens); print('expo', expo)
for nm, c in [(f'A L{L}', A[L]) for L in A] + [(f'B {k}', v) for k, v in Bc.items()] + [(f'A hist {k}', v) for k, v in Ahist.items()]:
    print(nm, {ch: round(c[ch]['speed'], 5) for ch in dev(c)}, 'axial', {t: '%.3e' % v for t, v in c['axial'].items()}, 'KN %.3e' % c['K_N'], 'oneG %.4f' % c['oneG'], 'U %.2e' % c['uniform_xy'])
print('cpu_h', out['cpu_h'])

"""EX-GC125 scorer (frozen predictions in spec/EX-GC125_plan.md) -> results/EX-GC125/EX-GC125_results.json.
C(tau) by inverse real FFT of Pi(Q_n), n = 0..T/2. CVM, our construction."""
import json, sys
from pathlib import Path
import numpy as np
ROOT = Path(__file__).resolve().parents[1]; OUT = ROOT / 'results/EX-GC125'; T = 64
R = {}
for p in (OUT / 'records').glob('*.json'):
    r = json.loads(p.read_text()); R[(r['m'], r['pol'], r['spin'], r['Ls'], r['n'])] = r
SER = {'spin_0.1_xy': (0.1, 'xy', 1, 12), 'spin_0.1_p': (0.1, 'p', 1, 12), 'spin_0.2_xy': (0.1 * 2, 'xy', 1, 12),
       'hodge_0.1_xy': (0.1, 'xy', 0, 12), 'spin_0.1_xy_Ls14': (0.1, 'xy', 1, 14)}
EVEN = list(range(4, 31, 2)); T0S = list(range(4, 19, 2))


def series(key):
    m, pol, sp, Ls = SER[key]; v = [R.get((m, pol, sp, Ls, n)) for n in range(T // 2 + 1)]
    if None in v: return None
    Pi = np.array([x['resp']['Pi'] for x in v]); im = max(x['resp']['imag'] for x in v)
    return np.fft.irfft(Pi, n=T), im


out = {}
for k in SER:
    s = series(k)
    if s is None: out[k] = None; continue
    C, im = s; sg = np.sign(C[4]); eig = []
    for t0 in T0S:
        H = sg * np.array([[C[t0 + 2 * i + 2 * j] for j in range(4)] for i in range(4)]); e = np.linalg.eigvalsh(H); eig.append(float(e[0] / e[-1]))
    out[k] = dict(C={t: float(C[t]) for t in range(0, 33, 2)}, signs=[int(np.sign(C[t])) for t in EVEN], imag=im, hankel_min_rel=eig,
                  Eeff={t: (float(0.5 * np.log(C[t] / C[t + 2])) if C[t] * C[t + 2] > 0 else None) for t in EVEN})
ok = all(out.values())
G0 = dict(pass_=bool(ok and all(min(abs(v['C'][t]) for t in v['C']) >= 1e-10 * abs(v['C'][0]) and v['imag'] <= 1e-12 for v in out.values())))
s0 = ok and out['spin_0.1_xy']['signs'][0]
h = out.get('hodge_0.1_xy')
P1 = dict(sign_flip=bool(h and any(x == -s0 for x in h['signs'])), hankel_neg=bool(h and min(h['hankel_min_rel']) < -1e-8))
P1['pass_'] = P1['sign_flip'] or P1['hankel_neg']
P2 = {}
for k in ('spin_0.1_xy', 'spin_0.1_p', 'spin_0.2_xy'):
    v = out[k]; P2[k] = dict(one_sign=bool(v and len(set(v['signs'])) == 1), hankel_min=v and min(v['hankel_min_rel']))
P2['pass_'] = bool(ok and all(P2[k]['one_sign'] and P2[k]['hankel_min'] >= -1e-8 for k in ('spin_0.1_xy', 'spin_0.1_p', 'spin_0.2_xy')))
core_h = sum(r['cpu_s'] for r in R.values()) / 3600
res = dict(series=out, G0=G0, P1=P1, P2=P2, core_h=core_h, n_records=len(R))
(OUT / 'EX-GC125_results.json').write_text(json.dumps(res, indent=1) + '\n')
print(json.dumps(dict(G0=G0, P1=P1, P2=P2, core_h=core_h), indent=1))
for k, v in out.items():
    if v: print(k, v['signs'], ['%.2e' % v['C'][t] for t in (0, 4, 8, 16, 24, 32)], 'hankel', '%.1e' % min(v['hankel_min_rel']), 'Eeff', {t: v['Eeff'][t] and round(v['Eeff'][t], 3) for t in (4, 8, 16, 24)})

"""EX-GC172 Stage A scorer (frozen spec: spec/EX-GC172_plan.md section 6). Reads results/EX-GC172/records ->
results/EX-GC172/EX-GC172_A_score.json. Our construction."""
import json
from pathlib import Path
import numpy as np
ROOT = Path(__file__).resolve().parents[1]; OUT = ROOT / 'results/EX-GC172'
Q = 0.02; C = 0.0179
R = {}
for p in (OUT / 'records').glob('*.json'):
    r = json.loads(p.read_text()); R[(round(r['m'], 6), r['L'])] = r


def tower(n):
    j = np.arange(n)
    return np.abs(np.sin((2 * j + 1) * np.pi / (2 * n))), np.abs(np.sin(j * np.pi / n))


def D(m, L):
    r = R[(round(float(m), 6), L)]; return (r['x']['Pi'] - r['uni']['Pi']) / Q ** 2


def U(m, L):
    return R[(round(float(m), 6), L)]['uni']['Pi']


def xlnx(v):
    v = np.asarray(v) ** 2; return float(np.sum(np.where(v > 0, v * np.log(np.where(v > 0, v, 1)), 0)))


res = dict(by_n={}, G1=json.loads((OUT / 'G1.json').read_text())['pass_'])
D0 = {L: D(0.0, L) for L in (20, 24, 28)}
K8 = sum(D(m, 24) for m in tower(8)[0]) - sum(D(m, 24) for m in tower(8)[1])
res['G3'] = dict(D0=D0, change=abs(D0[28] - D0[24]), bound=0.03 * abs(K8), pass_=bool(abs(D0[28] - D0[24]) <= 0.03 * abs(K8)))
for n in (4, 6, 8):
    f, b = tower(n)
    K = {L: sum(D(m, L) for m in f) - sum(D(m, L) for m in b) for L in (20, 24)}
    Kbare = sum(D(m, 24) for m in f); Ubare = sum(U(m, 24) for m in f); Upair = Ubare - sum(U(m, 24) for m in b)
    s = xlnx(f) - xlnx(b); fc = C * s
    g2 = abs(K[24] - K[20]) <= 0.03 * abs(K[24]); resolved = g2 and res['G3']['pass_']
    d = dict(K_paired=K, STr_m2lnm2=s, forecast=fc, ratio=K[24] / fc, G2=bool(g2), resolved=bool(resolved),
             K_bare=Kbare, tadpole_bare=Ubare, tadpole_paired=Upair, tadpole_ratio=abs(Upair / Ubare),
             F3=bool(abs(Upair) <= 1e-3 * abs(Ubare)), F4=bool(Kbare > 0 and abs(Ubare) > Kbare))
    d['F1'] = bool(K[24] < 0) if resolved else None
    d['F2'] = (bool(0.8 <= d['ratio'] <= 1.2) if n in (6, 8) else bool(K[24] < 0)) if resolved else None
    res['by_n'][n] = d
res['cpu_core_h'] = (sum(r['cpu_s'] for r in R.values()) + json.loads((OUT / 'G1.json').read_text())['cpu_s']) / 3600
(OUT / 'EX-GC172_A_score.json').write_text(json.dumps(res, indent=1) + '\n')
print(json.dumps(res, indent=1))

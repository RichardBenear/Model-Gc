"""EX-GC126 scorer (frozen predictions in spec/EX-GC126_plan.md); C(tau) by inverse real FFT. CVM, our construction."""
import json, sys
from pathlib import Path
import numpy as np
sys.path.insert(0, str(Path(__file__).resolve().parent))
ROOT = Path(__file__).resolve().parents[1]; OUT = ROOT / 'results/EX-GC126'; T = 64
R = {(r['m'], r['pol'], r['n']): r for r in (json.loads(p.read_text()) for p in (OUT / 'records').glob('*.json'))}
out = {}
for m, pol in ((0.1, 'xy'), (0.1, 'p'), (0.2, 'xy')):
    v = [R.get((m, pol, n)) for n in range(33)]
    if None in v: out[f'{m}_{pol}'] = None; continue
    C = np.fft.irfft(np.array([x['resp']['Pi'] for x in v]), n=T); sg = np.sign(C[4]); eig = []
    for t0 in range(4, 19, 2):
        e = np.linalg.eigvalsh(sg * np.array([[C[t0 + 2 * i + 2 * j] for j in range(4)] for i in range(4)])); eig.append(float(e[0] / e[-1]))
    out[f'{m}_{pol}'] = dict(m=m, C={t: float(C[t]) for t in range(0, 33, 2)}, signs=[int(np.sign(C[t])) for t in range(4, 31, 2)],
                            imag=max(x['resp']['imag'] for x in v), hankel_min=min(eig),
                            Eeff={t: (float(0.5 * np.log(C[t] / C[t + 2])) if C[t] * C[t + 2] > 0 else None) for t in range(4, 31, 2)})
ok = all(out.values()); edge = json.loads((OUT / 'edge.json').read_text()) if (OUT / 'edge.json').exists() else None
G0 = dict(edge_jump=edge and edge['jump'], pass_=bool(ok and edge and abs(edge['jump']) <= 1e-12 and all(
    min(abs(c) for c in v['C'].values()) >= 1e-10 * abs(v['C'][0]) and v['imag'] <= 1e-12 for v in out.values())))
P2 = dict(pass_=bool(ok and all(len(set(v['signs'])) == 1 and v['hankel_min'] >= -1e-8 for v in out.values())))
P3 = {k: v and v['Eeff'][16] for k, v in out.items()}
P3['pass_'] = bool(ok and all(out[k]['Eeff'][16] is not None and out[k]['Eeff'][16] >= 0.9 * 2 * out[k]['m'] for k in out))
core_h = sum(r['cpu_s'] for r in R.values()) / 3600 + (edge['cpu_s'] / 3600 if edge else 0)
res = dict(series=out, G0=G0, P2=P2, P3=P3, core_h=core_h, n_records=len(R))
(OUT / 'EX-GC126_results.json').write_text(json.dumps(res, indent=1) + '\n')
print(json.dumps(dict(G0=G0, P2=P2, P3=P3, core_h=core_h), indent=1))
for k, v in out.items():
    if v: print(k, v['signs'], ['%.2e' % v['C'][t] for t in (0, 4, 8, 16, 24, 32)], 'hankel %.1e' % v['hankel_min'], {t: v['Eeff'][t] and round(v['Eeff'][t], 3) for t in (4, 8, 16, 24)})

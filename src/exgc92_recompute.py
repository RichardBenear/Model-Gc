"""EX-GC92 separate recomputation path: rebuild E_N, F and the predictions from the raw records without exgc91/exgc92 code.
Prediction via an explicit real cosine-sum Green matrix (mean-zero, periodic) from the archived kernel.
Shared dependencies: the saved Delta values, charge arrays and kernels (not a second simulation)."""
import json, pathlib, numpy as np
R = pathlib.Path(__file__).resolve().parent.parent / 'results' / 'EX-GC92'; L = 32; LT = 32
cal = json.loads((R / 'EX-GC92_calibration.json').read_text()); res = json.loads((R / 'EX-GC92_results.json').read_text())
x = np.arange(L); worst = {}
for rule in 'GA':
    Pi = {int(k): v for k, v in cal['Pi' + rule].items()}
    Gm = np.zeros((L, L))
    for k in range(1, L):
        Gm += np.cos(2 * np.pi * k * (x[:, None] - x[None, :]) / L) / Pi[min(k, L - k)]
    Gm /= L * LT ** 2
    for dl in ('0.03', '0.02', '0.01'):
        q = np.array(cal['C2'][rule][dl]); run = lambda t: res['runs'][f'{rule}:{t}']['Delta']
        EN = {d: run(f'pair{dl}_{d}') - 2 * run(f'single{dl}') for d in range(4, 17)}
        Ep = {d: -q @ Gm @ np.roll(q, d) for d in range(4, 17)}
        eE = max(abs(EN[d] / Ep[d] - 1) for d in EN); eF = max(abs((EN[d + 1] - EN[d]) / (Ep[d + 1] - Ep[d]) - 1) for d in range(4, 16))
        agree = max(abs(Ep[d] - cal['pred'][rule][dl]['E_pred'][str(d)]) / abs(Ep[d]) for d in Ep)
        attractive = all(EN[d + 1] - EN[d] > 0 for d in range(4, 16))
        worst[f'{rule}{dl}'] = dict(maxrelE=eE, maxrelF=eF, pred_agreement=agree, attractive=attractive)
        print(rule, dl, f'E {eE:.4%}  F {eF:.4%}  pred agree {agree:.1e}  attractive {attractive}')
(R / 'EX-GC92_recompute.json').write_text(json.dumps(worst, indent=1) + '\n')

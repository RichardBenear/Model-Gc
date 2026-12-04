"""EX-GC101 separate recomputation (not through exgc101_score): continuum from the improved-mass (m - g^2 a/8) runs
with a quadratic in a over Ns = 18-22, Q_c rebuilt from stored T, Mm, W pieces, infinite box from L = 8 and 10 only
(two-point 1/L^2), and the plain-action continuum from a linear fit over Ns = 20-22 for comparison. Shared dependency:
the stored records. Our construction; not LaViolette's Model G and not Chain Theory."""
import json
from pathlib import Path
import numpy as np
ROOT = Path(__file__).resolve().parents[1]; REC = ROOT / 'results/EX-GC101/records'
MS = (0.1, 0.3, 1.0); LS = (6.0, 8.0, 10.0)
C = {(r['Ns'], round(r['L'], 6), r['m'], r['shift']): r for n in (12, 14, 16, 18, 20, 22) for r in json.loads((REC / f'chain_Ns{n}.json').read_text())['cases']}
def q(r, c): x = r['rel']; return 2 * x['T'] + x['Mm'] + c * x['W']
def cont(L, m, f, sh, ns, deg):
    a = np.array([L / n for n in ns]); return float(np.polyfit(a, [f(C[(n, round(L, 6), m, sh)]) for n in ns], deg)[-1])
out = {}
for m in MS:
    d = {}
    for tag, sh, ns, deg in (('shift_q', True, (18, 20, 22), 2), ('plain_lin', False, (20, 22), 1)):
        E = [cont(L, m, lambda r: r['rel']['E'], sh, ns, deg) for L in LS]; Q0 = [cont(L, m, lambda r: q(r, 0), sh, ns, deg) for L in LS]
        W = [cont(L, m, lambda r: r['rel']['W'], sh, ns, deg) for L in LS]
        two = lambda y: (y[2] * 10 ** 2 - y[1] * 8 ** 2) / (10 ** 2 - 8 ** 2)       # X_inf from L = 8, 10
        d[tag] = dict(E_L=E, Q0_L=Q0, M_inf=two(E), Q0_inf=two(Q0), Q0_over_M=two(Q0) / two(E), W_over_E=two(W) / two(E),
                      Q0_minus_E_L=[Q0[i] - E[i] for i in range(3)], twoK_L=[2 * (E[i] - two(E)) for i in range(3)])
    out[f'{m:g}'] = d
(ROOT / 'results/EX-GC101/EX-GC101_recompute.json').write_text(json.dumps(out, indent=1) + '\n')
for m, d in out.items():
    for tag, v in d.items():
        print(m, tag, 'E_L', [round(x, 4) for x in v['E_L']], 'M_inf %.4f Q0_inf %.4f Q0/M %.4f W/E %.3f' % (v['M_inf'], v['Q0_inf'], v['Q0_over_M'], v['W_over_E']),
              'Q0-E', [round(x, 4) for x in v['Q0_minus_E_L']], '2K', [round(x, 4) for x in v['twoK_L']])

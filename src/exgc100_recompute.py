"""EX-GC100 separate recomputation from stored records (not through exgc100_score): h^2 Richardson from h = 0.2 and 0.1
(not 0.14/0.1), Q_p from the g = 5e-5 rates, Q_a rebuilt from energy pieces (2 E_hop + E_mass + s E_int), M_i from the
u = 0.05 point alone with its own h^2 limit. Shared dependency: the stored records. Our construction; not LaViolette's Model G."""
import json
from pathlib import Path
import numpy as np
ROOT = Path(__file__).resolve().parents[1]; REC = ROOT / 'results/EX-GC100/records'
WS = (0.9, 0.75, 0.6); S = dict(C=3, s1=1, s2=2, s3=3, s4=4)
R = {(h, w): json.loads((REC / f'body_h{h:g}_w{w:g}.json').read_text()) for h in (0.2, 0.1) for w in WS}
lim = lambda f, w: (4 * f(R[(0.1, w)]) - f(R[(0.2, w)])) / 3
def qp(r, cp): F = r['couplings'][cp]['F']; return -(F['5e-05_0.005'] - F['-5e-05_0.005']) / 1e-4
def qa(r, cp): return 2 * r['E_hop'] + r['E_mass'] + (S[cp] * r['E_int'] if cp in S else r['E_os'] + 2 * r['E_cross'])
out = {}
for w in WS:
    d = dict(Eint_E=lim(lambda r: r['E_int'] / r['E'], w), M05_E=lim(lambda r: r['boost']['0.05']['M'] / r['E'], w))
    for cp in ('C', 's1', 's2', 's3', 's4', 'R1mono'):
        d[cp] = dict(Qp_Qa=lim(lambda r: qp(r, cp) / qa(r, cp), w), Qp_E=lim(lambda r: qp(r, cp) / r['E'], w),
                     Qa_check=max(abs(qa(R[(h, w)], cp) / R[(h, w)]['couplings'][cp]['Q_a'] - 1) for h in (0.2, 0.1)))
    out[f'{w:g}'] = d
eta = {cp: out['0.9'][cp]['Qp_E'] - out['0.6'][cp]['Qp_E'] for cp in ('C', 's1', 's2', 's3', 's4', 'R1mono')}
sl, ic = np.polyfit([1, 2, 3, 4], [eta[f's{s}'] for s in (1, 2, 3, 4)], 1); out['eta'] = eta; out['s_zero'] = -ic / sl
(ROOT / 'results/EX-GC100/EX-GC100_recompute.json').write_text(json.dumps(out, indent=1) + '\n')
for w in WS:
    d = out[f'{w:g}']; print(w, 'Eint/E %.5f M05/E %.6f' % (d['Eint_E'], d['M05_E']), ' '.join('%s Qp/Qa %.5f Qp/E-1 %.5f fc %.5f' % (
        cp, d[cp]['Qp_Qa'], d[cp]['Qp_E'] - 1, -(3 - S[cp]) * d['Eint_E'] if cp in S else float('nan')) for cp in ('C', 's1', 's2', 's3', 's4')),
        'Qa_check %.0e' % max(d[cp]['Qa_check'] for cp in S))
print('eta', {k: round(v, 5) for k, v in eta.items()}, 's_zero %.4f' % out['s_zero'])

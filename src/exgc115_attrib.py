"""EX-GC115 attribution check (post hoc, no new lattice compute): which flavours carry GC114's negative TT spectral weight?
Single-flavour subtracted kernel F(Q^2) = [Pi(Q) - Pi(0)]/(2 Qhat^2) (unit-norm xy, momentum along t) from the GC114
records. Fit F'(0) per flavour mass m to a + s ln m + b m^2. Continuum: a field whose one-loop action contains
W = (c/120)(1/16 pi^2) ln(m) Int C^2 (heat-kernel a2; c = 1 real scalar, 6 Dirac, 13 massive vector, ...) gives
s = c/(120 * 16 pi^2), using Int C^2 = (1/2) Int h^TT box^2 h^TT. Positive-norm fields have c > 0.
Hodge decomposition: ln det(D_g + m) = (1/2) sum_k ln det(Delta_k + m^2) = A_0 + A_1 + A_2 + A_3 (+ local), with
(1/2) A_k = one massive k-form (Proca type). So W_F = -ln det = -2 x (massive forms of degree 0-3): c = -2(1 + 13 + 13 + 1) = -56.
Four Dirac spinors with spinor metric coupling would give c = +24. -> results/EX-GC115/attribution.json. CVM, our construction."""
import json, sys
from pathlib import Path
import numpy as np
ROOT = Path(__file__).resolve().parents[1]; R = {}
for p in (ROOT / 'results/EX-GC114/records').glob('*.json'):
    r = json.loads(p.read_text()); R.setdefault((round(r['m'], 6), r['L']), {})[round(r['Q'], 6)] = r['resp']['Pi']
rows = []
for (m, L), d in sorted(R.items()):
    Qs = [q for q in sorted(d) if 0 < q <= 0.0301]
    if len(Qs) < 3: continue
    x = np.array([4 * np.sin(q / 2) ** 2 for q in Qs]); F = np.array([(d[q] - d[0.0]) / 2 / xx for q, xx in zip(Qs, x)])
    rows.append(dict(m=m, L=L, Q=Qs, dF0=float(np.polyfit(x, F, 2)[-2])))
use = {}                                                     # one value per mass: largest L
for r in rows: use[r['m']] = r if r['m'] not in use or r['L'] > use[r['m']]['L'] else use[r['m']]
ms = np.array(sorted(use)); ds = np.array([use[m]['dF0'] for m in ms]); unit = 1 / (120 * 16 * np.pi ** 2)
fits = {}
for name, cols in (('a+s ln m', [np.ones_like(ms), np.log(ms)]), ('a+s ln m+b m^2', [np.ones_like(ms), np.log(ms), ms ** 2])):
    A = np.column_stack(cols); sol = np.linalg.lstsq(A, ds, rcond=None)[0]
    fits[name] = dict(coef=sol.tolist(), s=float(sol[1]), c_eff=float(sol[1] / unit), max_resid=float(np.abs(ds - A @ sol).max()))
# consistency with GC114's balanced F'(0): sum_w s ln m (STr 1 = STr M^2 = 0 remove a, b)
sys.path.insert(0, str(ROOT / 'src')); from exgc113 import SPEC
res = json.loads((ROOT / 'results/EX-GC114/EX-GC114_results.json').read_text()); s = fits['a+s ln m+b m^2']['s']; cons = {}
for tag, spec, mu in (('C01', 'C', 0.1), ('A01', 'A', 0.1), ('C005', 'C', 0.05)):
    pred = s * sum(w * np.log(f * mu) for f, w in SPEC[spec]); meas = res['data'][tag]['fits']['poly4']['dF0'] / mu ** 2
    cons[tag] = dict(pred=float(pred), meas=float(meas), ratio=float(pred / meas))
out = dict(per_flavour=rows, used_masses=ms.tolist(), fits=fits, c_unit=unit, continuum=dict(hodge_forms=-56, four_dirac=24), gc114_consistency=cons)
(ROOT / 'results/EX-GC115/attribution.json').write_text(json.dumps(out, indent=1) + '\n')
for k, v in fits.items(): print(k, 'c_eff %.2f' % v['c_eff'], 'max resid %.1e' % v['max_resid'])
for k, v in cons.items(): print(k, 'pred %.4e meas %.4e ratio %.4f' % (v['pred'], v['meas'], v['ratio']))

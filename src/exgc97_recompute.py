"""EX-GC97 separate recomputation from the raw records (not through exgc97_score): Q_a rebuilt from the stored energy pieces
and the Stage A exponents, Q_p from the stored momentum rates, M_i from the stored boost momenta, h^2 Richardson limits.
Shared dependency: the records (src/exgc97.py). Our construction; not LaViolette's Model G and not Chain Theory."""
import json
from pathlib import Path
ROOT = Path(__file__).resolve().parents[1]; REC = ROOT / 'results/EX-GC97/records'
R = {(r['h'], r['w']): r for r in (json.loads(p.read_text()) for p in REC.glob('body_*.json'))}
EXP = dict(C=(2, 1, 2, 2), R1site=(2, 1, 1, 2), R1nn=(2, 1, 2, 2))   # hop, mass, on-site monomials, cross monomial
out = {}
for (h, w), r in sorted(R.items()):
    row = {}
    Mi = 4 / 3 * r['boost']['0.05']['P'] / (0.05 * (1 - 0.05 ** 2) ** -0.5) - 1 / 3 * r['boost']['0.1']['P'] / (0.1 * (1 - 0.01) ** -0.5)
    for c, e in EXP.items():
        Qa = e[0] * r['E_hop'] + e[1] * r['E_mass'] + e[2] * r['E_os'] + e[3] * r['E_cross']; F = r['couplings'][c]['F']
        Qp = (F['-0.0001_0.005'] - F['0.0001_0.005']) / 2e-4
        row[c] = dict(Qa_rebuilt_vs_record=Qa / r['couplings'][c]['Q_a'] - 1, Qa_over_Mi=Qa / Mi, Qp_over_Mi=Qp / Mi, Qp_over_Qa=Qp / Qa)
    row['M_over_E'] = Mi / r['E']; row['forecast_R1site'] = 1 - r['E_os'] / r['E']; out[f'{h:g}_{w:g}'] = row
lim = {}
for w in (0.9, 0.7, 0.5):
    a, b = out[f'0.1_{w:g}'], out[f'0.05_{w:g}']
    lim[f'{w:g}'] = {c: dict(Qp_over_Mi=b[c]['Qp_over_Mi'] + (b[c]['Qp_over_Mi'] - a[c]['Qp_over_Mi']) / 3,
                             Qp_over_Qa=b[c]['Qp_over_Qa'] + (b[c]['Qp_over_Qa'] - a[c]['Qp_over_Qa']) / 3) for c in EXP}
    lim[f'{w:g}']['forecast_R1site'] = b['forecast_R1site']
out['h2_limits'] = lim
(ROOT / 'results/EX-GC97/EX-GC97_recompute.json').write_text(json.dumps(out, indent=1) + '\n')
print(json.dumps(lim, indent=1)); print('max |Qa rebuilt/record - 1|', max(abs(v[c]['Qa_rebuilt_vs_record']) for k, v in out.items() if k != 'h2_limits' for c in EXP))

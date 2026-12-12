"""EX-GC142 scorer (frozen with the plan, spec/EX-GC142_plan.md).  Reads records + recompute; writes results.
  python src/exgc142_score.py"""
import json, os
from pathlib import Path
ROOT = Path(__file__).resolve().parents[1]; REC = Path(os.environ.get('GC142_REC', ROOT / 'results/EX-GC142/records'))
K_DK = dict(G=4.8585, A=2.4709)          # EX-GC90 (m = 0.2, L = 32), PI CLOSED
SHIFT = dict(G=0.5, A=0.25)


def main():
    ld = lambda n: json.loads((REC / n).read_text())
    g = ld('gate_L16_G.json')['gates']; rc = json.loads((REC.parent / 'EX-GC142_recompute.json').read_text())
    P = {(L, r): ld(f'prod_L{L}_{r}.json') for L in (48, 64) for r in 'GA'}
    S = {}
    S['G1 free dispersion < 1e-12'] = g['G1_dispersion_err'] < 1e-12
    S['G2 gauge modes stay zero (< 1e-10), gap > 1e-3'] = g['G2_max_gauge_eig'] < 1e-10 and g['G2_min_gap'] > 1e-3
    S['G3 uniform N^2 scaling < 1e-12'] = g['G3_uniform_rel'] < 1e-12
    S['G4 Richardson eps stability < 1e-3 (all rows)'] = all(row['C_eps'] < 1e-3 for d in P.values() for row in d['rows'])
    S['R1 full-3D path = block path, L8 (< 1e-8)'] = all(v['abs_diff'] < 1e-8 for v in rc['R1'].values())
    S['R2 eps1 = analytic flat spectrum (< 1e-12)'] = all(v['rel'] < 1e-12 for v in rc['R2'].values())
    S['R3 K refit (< 1e-9)'] = all(v['abs_diff'] < 1e-9 for v in rc['R3'].values())
    tab = {}
    for (L, r), d in P.items():
        K, e1 = d['fit']['K'], d['eps1']; delta = K / e1 + SHIFT[r]
        tab[f'L{L}_{r}'] = dict(K=K, eps1=e1, K_over_eps1=K / e1, delta=delta, delta_L2=delta * L * L, Pi0_fit=d['fit']['Pi0_fit'],
                                j4_minus_pred=d['fit']['j4'] - d['fit']['j4_pred'], K_total=K_DK[r] + K, ratio_to_DK=K / K_DK[r])
    S['F1 K_gamma < 0, both rules, L48 and L64'] = all(v['K'] < 0 for v in tab.values())
    S['F2 |delta|*L^2 in [0.36, 0.46] and |delta| < 3e-4'] = all(0.36 <= abs(v['delta_L2']) <= 0.46 and abs(v['delta']) < 3e-4 for v in tab.values())
    S['F3 K_A - K_G = eps1/4 to 1e-6 eps1'] = all(abs(tab[f'L{L}_A']['K'] - tab[f'L{L}_G']['K'] - tab[f'L{L}_G']['eps1'] / 4) < 1e-6 * tab[f'L{L}_G']['eps1'] for L in (48, 64))
    S['F4 |Pi0_fit| < 3e-5 (LNO leaves no mass term)'] = all(abs(v['Pi0_fit']) < 3e-5 for v in tab.values())
    S['F5 K_DK + K_gamma > 0, both rules'] = all(v['K_total'] > 0 for v in tab.values())
    res = dict(scores={k: ('pass' if v else 'FAIL') for k, v in S.items()}, table=tab, gates=g,
               core_h=json.loads((REC.parent / 'ledger.json').read_text())['core_h'])
    (REC.parent / 'EX-GC142_results.json').write_text(json.dumps(res, indent=1, default=float) + '\n')
    for k, v in res['scores'].items(): print(f'{v:5s} {k}')
    for k, v in tab.items(): print(k, {a: round(b, 8) for a, b in v.items()})


if __name__ == '__main__':
    main()

"""EX-GC191 scorer for the frozen forecasts (spec/EX-GC191_plan.md, Amendment 1).  python src/exgc191_score.py"""
import json
from pathlib import Path
D = Path('results/EX-GC191'); r = json.loads((D / 'EX-GC191_results.json').read_text()); a = list(r['arms'].values())
near = lambda x, t, tol: abs(x - t) <= tol * abs(t)
S = dict(
 G1=all(o['C_control']['max'] < 0 for o in a),
 F1=all(o['A']['min'] > 0 and near(o['A']['mean'], 1, .1) for o in a),
 F2=all(abs(o['A_dust_slope'] + 1) <= .1 for o in a),
 F3=r['F3']['offset_maxdiff'] < 1e-10 and r['F3']['matter_maxdiff'] > 1e-3,
 F4=all(o['B']['min'] > 0 and near(o['B']['mean'], o['A']['mean'], .15) for o in a),
 S1=all(near(o[f'D1_a{x}']['mean'], -1 / x, .15) for o in a for x in (.5, 1.0)),
 S2=all(near(o['D2_inverse']['mean'], -1, .1) for o in a),
 S3=all(o['D3_exchange']['min'] > 0 for o in a),
 S4=all(v['odd_switch_words'] == 0 for v in r['S4'].values()),
 S5=all(near(o[f'D5_beta{b:+.0f}_realmatter']['mean'], 1, .15) and near(o[f'D5_beta{b:+.0f}_phasematter']['mean'], b, .15) for o in a for b in (2., -2.)),
 S6=r['S6']['random']['frac_neg_at_zero'] >= .1 and r['S6']['random']['n_neg_at_dominant'] + r['S6']['periodic']['n_neg_at_dominant'] == 0)
(D / 'EX-GC191_score.json').write_text(json.dumps(S, indent=1)); print(S)

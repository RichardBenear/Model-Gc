"""EX-GC93: apply the frozen P2-failure gating rule to the archived force scores (Codex 93 review).
Rule (plan): if P2 fails, amplitude scoring is invalid wherever 3*eps_F >= 10% of |F_pred|, i.e. |F_pred| <= 30*eps_F.
The driver's stored P5 mask used only the separate exclusion |F_pred| < 3*eps_F. This writes the corrected mask;
it does not change any registered verdict stated in the note (which already applied the rule by hand)."""
import json, pathlib
R = pathlib.Path(__file__).resolve().parent.parent / 'results' / 'EX-GC93'
cal = json.loads((R / 'EX-GC93_calibration.json').read_text()); res = json.loads((R / 'EX-GC93_results.json').read_text())
out = {}
for key, s in res['analysis'].items():
    if ':' not in key: continue
    L, dl = key.split(':'); B = cal['boxes'][L]; eF = B['C3']['eps_F']; p2 = B['C3']['P2_pass']
    rows = s['P5']['rows']; elig = {k: (p2 or abs(v['pred']) > 30 * eF) for k, v in rows.items()}
    out[key] = dict(P2_pass=p2, eps_F=eF, eligible=elig, n_eligible=sum(elig.values()), n_total=len(elig),
                    P5_pass_eligible=all(v['ok'] for k, v in rows.items() if elig[k]),
                    sign_margin_in_epsF={k: v['meas'] / eF for k, v in rows.items()})
    print(key, f"{sum(elig.values())}/{len(elig)} eligible", 'P5 eligible pass', out[key]['P5_pass_eligible'],
          'excluded', [k for k, e in elig.items() if not e])
(R / 'EX-GC93_P2_gating.json').write_text(json.dumps(out, indent=1) + '\n')

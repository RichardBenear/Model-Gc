"""EX-GC77 post hoc diagnosis (reading, not registered): why coupled-minus-control is not a clean gravity signal.
Reads only results/EX-GC77/h*_*.json. Writes results/EX-GC77/diag.json."""
import json, math, pathlib
D = pathlib.Path(__file__).resolve().parents[1] / 'results' / 'EX-GC77'
out = {}
for h in ('0.2', '0.15'):
    r = {j: json.loads((D / f'h{h}_{j}.json').read_text()) for j in ('rest_c', 'rest_0', 'mov_c4', 'mov_c3', 'mov_0')}
    d = r['rest_c']['d']; Q0 = r['rest_c']['rows'][0]['Q'][0]; newton = 4 * math.pi * 0.01 * Q0 ** 2 / (4 * math.pi * d ** 2)
    f0 = {j: r[j]['force0']['0.005'] for j in r}
    rel = {j: dict(t_end=r[j]['relax'][-1]['t'], Q_last_unit=r[j]['relax'][-1]['Q'] / r[j]['relax'][-3]['Q'] - 1) for j in r}
    g = 1 / math.sqrt(1 - 0.2 ** 2)
    dl = f0['mov_c4'] - f0['mov_c3']
    out[f'h{h}'] = dict(
        relax=rel, force0=f0, newton=newton,
        control_push_over_newton={j: f0[j] / newton for j in ('rest_0', 'mov_0')},
        coupled_minus_control_rest_over_newton=(f0['rest_c'] - f0['rest_0']) / newton,
        coupled_minus_control_mov4_over_newton=(f0['mov_c4'] - f0['mov_0']) / newton,
        # lambda difference: both coupled runs relaxed the same 6 units, so the Skyrme push nearly cancels
        F4_minus_F3=dl, F4_minus_F3_over_076newton=dl / (0.94 * newton) / g,
    )
(D / 'diag.json').write_text(json.dumps(out, indent=1)); print(json.dumps(out, indent=1))

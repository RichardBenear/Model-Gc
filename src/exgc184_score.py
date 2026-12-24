"""EX-GC184 scorer: frozen forecasts V1, V2, E1-E4 and readings V3 (LOG row 2026-12-24).
python src/exgc184_score.py -> results/EX-GC184/EX-GC184_score.json"""
import json
import numpy as np
R = lambda p: json.load(open(p))
run = lambda p: R(f'results/EX-GC184/EX-GC184_{p}.json')
ms = lambda a: [float(np.mean(a)), float(np.std(a, ddof=1) / np.sqrt(len(a)))]
L = 16; k1 = 2 * np.pi / L
s182 = R('results/EX-GC182/EX-GC182_amend1_score.json'); s183 = R('results/EX-GC183/EX-GC183_score.json')['parts']
a183 = R('results/EX-GC183/EX-GC183_amend1_score.json'); r182 = R('results/EX-GC182/EX-GC182_amend1.json')['runs']
B183 = lambda p: R(f'results/EX-GC183/EX-GC183_{p}.json')['B']
B = {'fem_m0.5': (s182['random']['B_cross'][0] + s182['random']['B_plus'][0]) / 2, 'grid': (s182['grid']['B_cross'] + s182['grid']['B_plus']) / 2,
     'fem_m1.0': s183['fem_m1.0']['B'], 'kernel_m0.5': a183['m0.5']['B'], 'kernel_m1.0': a183['m1.0']['B']}
def Ulin(part, key):
    if part == 'fem_m0.5': kk = 'grid_eps0.01' if key == 'grid' else f'random_{key}_eps0.01'; return {p: r182[kk][p]['uni'] / 1e-4 for p in ('cross', 'plus')} if kk in r182 else None
    src = {'fem_m1.0': 'fem_m1.0', 'kernel_m0.5': 'kernel_nocut_m0.5', 'kernel_m1.0': 'kernel_nocut_m1.0'}[part]
    return {p: B183(src)[key][p]['0.01']['uni'] for p in ('cross', 'plus')}
out = dict(V={}, E={})
for part in ('fem_m0.5', 'fem_m1.0', 'kernel_m0.5', 'kernel_m1.0'):
    runs = run(part)['runs']; rows = {}
    for key, v in runs.items():
        ue = {p: v[p]['0.01'] / v['V'] for p in ('cross', 'plus')}; ul = Ulin(part, key)
        row = dict(U_exp_per_V=ue, U_exp_eps005_per_V={p: v[p].get('0.005', np.nan) / v['V'] for p in ('cross', 'plus')})
        if ul: row['U_lin_per_V'] = {p: ul[p] / v['V'] for p in ul}; row['vol_share'] = {p: 1 - ue[p] / row['U_lin_per_V'][p] for p in ul}
        rows[key] = row
    rnd = [k for k in rows if k != 'grid']
    ue_box = [np.mean(list(rows[k]['U_exp_per_V'].values())) for k in rnd]
    ul_box = [np.mean(list(rows[k]['U_lin_per_V'].values())) for k in rnd if 'U_lin_per_V' in rows[k]]
    o = dict(per_box=rows, U_exp_per_V=ms(ue_box), U_lin_per_V=ms(ul_box), vol_share=1 - np.mean(ue_box[:len(ul_box)]) / np.mean(ul_box))
    o['U_exp_over_2Bk2'] = ms([u / (2 * B[part] * k1 ** 2) for u in ue_box]); o['U_lin_over_2Bk2'] = float(np.mean(ul_box) / (2 * B[part] * k1 ** 2))
    if 'grid' in rows: o['grid'] = dict(U_exp_per_V=rows['grid']['U_exp_per_V'], U_lin_per_V=rows['grid'].get('U_lin_per_V'))
    if part.startswith('fem'): o['V1_pass'] = bool(o['U_exp_per_V'][0] > 0.1)
    else: o['V2_pass'] = bool(abs(o['U_exp_per_V'][0]) <= 3 * o['U_exp_per_V'][1])
    out['V'][part] = o
ETA181 = 0.0330; ETA183fem1 = s183['fem_m1.0']['eta']
for part in ('Efem_m0.5', 'Efem_m1.0', 'Ekernel_m0.5', 'Ekernel_m1.0'):
    runs = run(part)['runs']; o = {}
    for grp, keys in (('random', [k for k in runs if k != 'grid']), ('grid', [k for k in runs if k == 'grid'])):
        if not keys: continue
        d = {n: [np.mean([runs[k]['slab'][f'{n}_c{c}']['S_per_area'] for c in (0.5, 4.5)]) for k in keys] for n in ('100', '110', '111')}
        dm = {n: float(np.mean(v)) for n, v in d.items()}; box = [np.mean([d[n][i] for n in d]) for i in range(len(keys))]
        eta = ms(box) if len(box) > 1 else [float(box[0]), float('nan')]
        bk = 'grid' if grp == 'grid' else part[1:]
        g = dict(eta_dir=dm, eta=eta, spread=float((max(dm.values()) - min(dm.values())) / np.mean(list(dm.values()))),
                 R=[eta[0] / (16 * np.pi * B[bk]), eta[1] / (16 * np.pi * B[bk])])
        if grp == 'grid': g['R_dir'] = {n: v / (16 * np.pi * B['grid']) for n, v in dm.items()}
        o[grp] = g
    out['E'][part] = o
E = out['E']; Rr = lambda p: E[p]['random']['R']
out['score'] = dict(
    V1=[out['V']['fem_m0.5']['V1_pass'], out['V']['fem_m1.0']['V1_pass']],
    V2=[out['V']['kernel_m0.5']['V2_pass'], out['V']['kernel_m1.0']['V2_pass']],
    E1=dict(eta_flat=E['Efem_m0.5']['random']['eta'], vs_ball=E['Efem_m0.5']['random']['eta'][0] / ETA181 - 1,
            spread=E['Efem_m0.5']['random']['spread'],
            pass_=bool(abs(E['Efem_m0.5']['random']['eta'][0] / ETA181 - 1) < 0.10 and E['Efem_m0.5']['random']['spread'] < 0.03)),
    E2=dict(R05=Rr('Efem_m0.5'), R10=Rr('Efem_m1.0'), ratio=Rr('Efem_m1.0')[0] / Rr('Efem_m0.5')[0],
            ratio_se=Rr('Efem_m1.0')[0] / Rr('Efem_m0.5')[0] * np.hypot(Rr('Efem_m1.0')[1] / Rr('Efem_m1.0')[0], Rr('Efem_m0.5')[1] / Rr('Efem_m0.5')[0]),
            pass_=bool(abs(Rr('Efem_m1.0')[0] / Rr('Efem_m0.5')[0] - 1) < 0.10), eta_m1_vs_ball_fit=E['Efem_m1.0']['random']['eta'][0] / ETA183fem1 - 1),
    E3=dict(spread=E['Efem_m0.5']['grid']['spread'], pass_=bool(E['Efem_m0.5']['grid']['spread'] > 0.10)),
    E4=dict(R05=Rr('Ekernel_m0.5'), R10=Rr('Ekernel_m1.0'), vs=[Rr('Ekernel_m0.5')[0] / 4.56 - 1, Rr('Ekernel_m1.0')[0] / 7.24 - 1],
            ratio=Rr('Ekernel_m1.0')[0] / Rr('Ekernel_m0.5')[0],
            pass_=bool(abs(Rr('Ekernel_m0.5')[0] / 4.56 - 1) < 0.15 and abs(Rr('Ekernel_m1.0')[0] / 7.24 - 1) < 0.15 and Rr('Ekernel_m1.0')[0] / Rr('Ekernel_m0.5')[0] > 1.3)))
out['cpu_core_h'] = sum(run(p)['cpu_s'] for p in ('fem_m0.5', 'fem_m1.0', 'kernel_m0.5', 'kernel_m1.0', 'Efem_m0.5', 'Efem_m1.0', 'Ekernel_m0.5', 'Ekernel_m1.0')) / 3600
json.dump(out, open('results/EX-GC184/EX-GC184_score.json', 'w'), indent=1, default=float)
print(json.dumps(out['score'], indent=1, default=float)); print({p: (v['U_exp_per_V'], v['U_lin_per_V'], round(v['vol_share'], 3), v['U_exp_over_2Bk2'], round(v['U_lin_over_2Bk2'], 1)) for p, v in out['V'].items()})
print('grid V', out['V']['fem_m0.5']['grid']); print('grid E', E['Efem_m0.5']['grid']); print('kernel spread', E['Ekernel_m0.5']['random']['spread'], E['Ekernel_m1.0']['random']['spread'], 'fem1 spread', E['Efem_m1.0']['random']['spread']); print('core-h', out['cpu_core_h'])

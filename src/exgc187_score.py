"""EX-GC187 scorer (frozen forecasts F1-F4, LOG row 2026-12-25). python src/exgc187_score.py -> EX-GC187_score.json"""
import json
import numpy as np
r = json.load(open('results/EX-GC187/EX-GC187_results.json')); runs = r['runs']; Ns = r['plan']['Ns']
get = lambda kind, N, key: np.array([v[key] for v in runs.values() if v['kind'] == kind and v['N'] == N], float)
out = dict(table={})
for kind in ('sprinkle', 'layer2', 'KR'):
    out['table'][kind] = {str(N): {k: [float(get(kind, N, k).mean()), float(get(kind, N, k).std(ddof=1))] for k in ('trW', 'Gamma', 'S_BD', 'links', 'relations', 'rank_pos')} for N in Ns}
sl = []
for v in runs.values():
    if v['kind'] == 'sprinkle' and v['N'] >= 256: sl.append(np.polyfit(np.log(np.arange(1, 11)), np.log(v['top10']), 1)[0])
l1 = [get('sprinkle', N, 'top10')[:, 0].mean() if False else np.mean([v['top10'][0] for v in runs.values() if v['kind'] == 'sprinkle' and v['N'] == N]) for N in Ns]
sN = float(np.polyfit(np.log(Ns), np.log(l1), 1)[0])
out['F1'] = dict(k_slope_mean=float(np.mean(sl)), k_slope_range=[float(min(sl)), float(max(sl))], lambda1_N_slope=sN,
                 pass_=bool(-1.15 <= np.mean(sl) <= -0.85 and 0.9 <= sN <= 1.1))
F2 = {}
for kind in ('layer2', 'KR'):
    for X in ('Gamma', 'trW'):
        d = {N: abs(get(kind, N, X).mean() - get('sprinkle', N, X).mean()) / N ** 2 for N in Ns}
        sgn = {N: float(np.sign(get(kind, N, X).mean() - get('sprinkle', N, X).mean())) for N in Ns}
        expo = float(np.polyfit(np.log(Ns[2:]), np.log([d[N] * N ** 2 for N in Ns[2:]]), 1)[0])
        F2[f'{kind}_{X}'] = dict(diff_over_N2={str(N): float(v) for N, v in d.items()}, sign=sgn[Ns[-1]], growth_exponent_256_1024=expo,
                                 drop_128_to_1024=float(1 - d[1024] / d[128]), sd_over_N2_1024=float(get(kind, 1024, X).std(ddof=1) / 1024 ** 2),
                                 pass_=bool(d[1024] < 0.7 * d[128]))
out['F2'] = F2; out['F2_pass'] = bool(all(v['pass_'] for v in F2.values()))
F3 = {}
for kind in ('layer2', 'KR', 'sprinkle'):
    q = {N: abs(get(kind, N, 'S_BD').mean()) / N ** 2 for N in Ns}
    F3[kind] = dict(absS_over_N2={str(N): float(v) for N, v in q.items()}, change_256_1024=float(q[1024] / q[256] - 1))
out['F3'] = F3; out['F3_pass'] = bool(abs(F3['layer2']['change_256_1024']) < 0.2 and abs(F3['KR']['change_256_1024']) < 0.2 and F3['sprinkle']['absS_over_N2']['1024'] < F3['sprinkle']['absS_over_N2']['256'])
out['entropy_reference_log_count_over_N2'] = dict(layer2=float(np.log(2) / 4), KR=float(np.log(2) / 4))   # leading log-counts (labelled)
out['cpu_s'] = r['cpu_s']
json.dump(out, open('results/EX-GC187/EX-GC187_score.json', 'w'), indent=1)
print(json.dumps({k: out[k] for k in ('F1', 'F2_pass', 'F3_pass')}, indent=1))
for k, v in F2.items(): print(k, v['diff_over_N2'], 'sign', v['sign'], 'exp', round(v['growth_exponent_256_1024'], 3), 'sd/N2', v['sd_over_N2_1024'])
for k, v in F3.items(): print('BD', k, v)
for kind in ('sprinkle','layer2','KR'): print(kind, {N: (round(out['table'][kind][N]['Gamma'][0],1), round(out['table'][kind][N]['trW'][0],1), out['table'][kind][N]['rank_pos'][0]) for N in ('128','1024')})

"""EX-GC147 Stage 0 scorer: gates G0-G3, readings N1, and the projection rule of spec/EX-GC147_plan.md (Stage 0, item
6).  Reads results/EX-GC147/stage0.  CVM, our construction.   python src/exgc147_score.py"""
import json, glob
from pathlib import Path
import numpy as np
ROOT = Path(__file__).resolve().parents[1]; S0 = ROOT / 'results/EX-GC147/stage0'
EH = 7.9e-5          # |Pi_TT| ~ EH * k^2 V per phase (continuum heat-kernel estimate, 1/(32 pi G), PV spectrum); projection only


def load(p): return json.loads(Path(p).read_text())


def main():
    res = {}
    g0 = load(S0 / 'G0.json')['out']
    res['G0'] = dict(smooth_maxrel=max(v['maxrel'] for k, v in g0.items() if 'smooth' in k),
                     rough_maxrel=max(v['maxrel'] for k, v in g0.items() if 'rough' in k), cases=len(g0), planned=8)
    res['G0']['verdict'] = ('smooth PASS, rough FAIL' if res['G0']['smooth_maxrel'] <= 1e-9 and res['G0']['rough_maxrel'] > 1e-9 else 'see numbers') + ' (seed 1 not run: timeout)'
    G1 = [load(p) for p in sorted(glob.glob(str(S0 / 'G1_*_d0.001.json')))]; rows = []
    for r in G1:
        for e in ('0.001', '-0.001'):
            x = r[e]; rows.append(dict(L=r['L'], kind=r['kind'], eps=e, maxdev=max(x['dev'].values()), mism=x['mismatch']['only_fast'] + x['mismatch']['only_full'],
                                       logdet=max(abs(v) for v in x['logdet_diff'].values()), speed=x['t_full'] / x['t_fast'], nrisky=x['nrisky'], N=r['N']))
    res['G1'] = dict(rows=rows, max_entry_dev=max(q['maxdev'] for q in rows), max_logdet_diff=max(q['logdet'] for q in rows),
                     mismatched_edges=sum(q['mism'] for q in rows), speedup_range=[min(q['speed'] for q in rows), max(q['speed'] for q in rows)])
    res['G1']['verdict'] = 'PASS' if res['G1']['max_entry_dev'] <= 1e-8 and res['G1']['mismatched_edges'] == 0 else 'FAIL'
    res['G1']['speedup_target_5x'] = 'met' if res['G1']['speedup_range'][0] >= 5 else 'not met everywhere (reading)'
    R = [load(p) for p in sorted(glob.glob(str(S0 / 'records/P_L*.json')))]; ok = [r for r in R if not r.get('error')]
    res['records'] = dict(done=len(R), failed=len(R) - len(ok))
    z = {}
    for r in ok:
        o = r['out']
        if 'exact_P' not in o: continue
        reps = np.array([q['P'] for q in o['reps']]); se = reps.std(ddof=1) / np.sqrt(len(reps))
        z.setdefault(o['L'], []).append(float((reps.mean() - o['exact_P']) / se))
    G2 = {}
    for L, zz in z.items():
        zz = np.array(zz[:10]); G2[L] = dict(n=len(zz), max_abs_z=float(np.abs(zz).max()), mean_z2=float(np.mean(zz ** 2)), z=zz.round(2).tolist())
    res['G2'] = G2
    res['G2_verdict'] = 'PASS' if all(v['max_abs_z'] <= 3 and 0.4 <= v['mean_z2'] <= 2.0 and v['n'] == 10 for v in G2.values()) and set(G2) == {4, 5} else 'FAIL or incomplete'
    g3 = {p.split('/')[-1]: load(p)['cut'] for p in sorted(glob.glob(str(S0 / 'G3_*.json')))}
    conv = {}
    for f, cut in g3.items():
        a, b = list(cut.values())[:2]
        conv[f] = {k: dict(lo=a[k], hi=b[k], rel=abs(b[k] - a[k]) / max(abs(b[k]), 1e-300)) for k in a}
    res['G3'] = dict(convergence=conv, verdict='FAIL (cutoff change > 1% for TT/CF at boxes 4-5; boxes 10-12 not run)')
    # N1 readings
    N1 = {}
    for L in sorted({r['out']['L'] for r in ok}):
        rr = [r['out'] for r in ok if r['out']['L'] == L]
        P = np.array([o.get('exact_P', np.mean([q['P'] for q in o['reps']])) for o in rr])
        rep_sd = np.array([np.std([q['P'] for q in o['reps']], ddof=1) for o in rr])
        cpu = np.array([r['cpu_s'] for r in ok if r['out']['L'] == L])
        N1[L] = dict(n=len(P), mean_P=float(P.mean()), sd_P=float(P.std(ddof=1)) if len(P) > 1 else None, se_P=float(P.std(ddof=1) / np.sqrt(len(P))) if len(P) > 1 else None,
                     probe_sd_per_rep=float(np.sqrt(np.mean(rep_sd ** 2))), N=float(np.mean([o['N'] for o in rr])),
                     cpu_s=float(cpu.mean()), t_combi=float(np.mean([o['t_combi'] for o in rr])), t_geo=float(np.mean([o['t_geo'] for o in rr])),
                     t_stoch=float(np.mean([o['t_stoch'] for o in rr])), t_exact=float(np.mean([o['t_exact'] for o in rr])),
                     solves=float(np.mean([o['solves'] for o in rr])), iters_per_solve=float(np.mean([o['bicg_iters'] / o['solves'] for o in rr])),
                     ncol=float(np.mean([o['ncol'] for o in rr])), nrisky_frac=float(np.mean([np.mean(sum(o['nrisky'].values(), [])) / o['N'] for o in rr])))
    res['N1'] = N1
    Ls = np.array([L for L in N1 if N1[L]['sd_P']]);
    if len(Ls) >= 2:
        sdv = np.array([N1[L]['sd_P'] for L in Ls]); res['N1_sd_exponent'] = float(np.polyfit(np.log(Ls), np.log(sdv), 1)[0])
        pr = np.array([N1[L]['probe_sd_per_rep'] for L in Ls]); res['N1_probe_exponent'] = float(np.polyfit(np.log(Ls), np.log(pr), 1)[0])
        nn = np.array([N1[L]['N'] for L in Ls])
        def fit(key):
            v = np.array([N1[L][key] for L in Ls]); b, a = np.polyfit(np.log(nn), np.log(v), 1); return lambda N: float(np.exp(a) * N ** b), float(b)
        # projection (frozen rule): minimal set at box 10 = TT n = 1-3 (cos, sin for each n + one uniform) + CF n = 1
        # (cos, sin, uniform): 10 channels vs 3 in Stage 0; builds and per-channel solves scale with the channel count
        L10 = 10; N10 = float(L10 ** 4); kf = 10 / 3
        fc, bc = fit('t_combi'); fg, bg = fit('t_geo'); fs, bs = fit('t_stoch')
        sd10 = float(np.exp(np.polyval(np.polyfit(np.log(Ls), np.log(sdv), 1), np.log(L10))))
        pr10 = float(np.exp(np.polyval(np.polyfit(np.log(Ls), np.log(pr), 1), np.log(L10))))
        reps10 = max(1.0, (2 * pr10 / sd10) ** 2)
        stoch_per_rep10 = fs(N10) / 3 * (1 + 10) / (1 + 3)          # Stage 0: 1 adjoint + 3 channel solves per probe
        t10 = fc(N10) + kf * fg(N10) + reps10 * stoch_per_rep10
        k1 = 2 * np.pi / L10; dP = 2 * EH * N10 * (9 - 1) * k1 ** 2        # signal difference P(n=3) - P(n=1)
        ns10 = 2 * (sd10 / (0.1 * dP)) ** 2
        cost = ns10 * t10 / 3600
        res['projection'] = dict(sd_P10=sd10, probe_sd_rep10=pr10, reps10=reps10, t_sample10_s=t10, exponents=dict(combi=bc, geo=bg, stoch=bs),
                                 signal_dP10=float(dP), samples10=float(ns10), cloud_core_h=float(cost), pc_core_h=float(cost * 2.5),
                                 rule='propose Stage 1 if cloud <= 60 (or PC <= 150); else stop and report',
                                 verdict='PROPOSE STAGE 1' if cost <= 60 else 'STOP AND REPORT')
    (S0 / 'stage0_scores.json').write_text(json.dumps(res, indent=1, default=float) + '\n')
    print(json.dumps({k: v for k, v in res.items() if k != 'G1'}, indent=1, default=float)[:6000]); print('G1', {k: v for k, v in res['G1'].items() if k != 'rows'})


if __name__ == '__main__': main()

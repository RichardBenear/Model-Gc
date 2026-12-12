"""EX-GC141 scorer (frozen with the plan, spec/EX-GC141_plan.md).  CVM, our construction.
  python src/exgc141_score.py   -> results/EX-GC141/EX-GC141_results.json"""
import json, sys
from pathlib import Path
import numpy as np
ROOT = Path(__file__).resolve().parents[1]; import os
REC = Path(os.environ.get('GC141_REC', ROOT / 'results/EX-GC141/records'))
MS = ('0.0', '0.6', '0.9', '1.2')
C4 = np.array([1.0, -2.4, 12.8 / 7, -3.0 / 7])              # STr M^0 = M^2 = M^4 = 0 on (0, .6, .9, 1.2)
C3 = np.array([1.0, -12.0 / 7, 5.0 / 7])                    # STr M^0 = M^2 = 0 on (.6, .9, 1.2)
TT_CONT_L4 = 0.00367                                        # continuum TT response, L4, eps .3, P4 (EX-GC137 B1 note)


def load():
    R = {}
    for p in sorted(REC.glob('*.json')):
        r = json.loads(p.read_text()); R.setdefault(r['tag'], {})[r['s']] = r
    return R


def leftovers(r):
    """per eps sign: D[m] = F(curved) - F(flat of mapped points), and the two PV combinations"""
    out = {}
    for e, o in r['out'].items():
        D = np.array([o['F'][m] - o['Fflat'][m] for m in MS]); out[e] = dict(D=D, P4=float(C4 @ D), P3=float(C3 @ D[1:]))
    return out


def usable(r):
    if 'error' in r or not r['out']: return False
    return all(o[b]['inc'] == 0 for o in r['out'].values() for b in ('curved', 'flat'))


def main():
    R = load(); res = {}; ok = {}
    g = R['gate'][0]['out']
    exact = [t for t in R if t not in ('gate', 'C4old')]
    resmax = max(o[b]['res'] for t in exact for r in R[t].values() if r.get('out') for o in r['out'].values() for b in ('curved', 'flat'))
    ok['G1'] = g['antiherm'] <= 1e-12 and g['spin_lift'] <= 1e-10 and g['const_vs_old'] <= 1e-9 and resmax <= 1e-10
    res['G1'] = dict(antiherm=g['antiherm'], spin_lift=g['spin_lift'], const_vs_old=g['const_vs_old'], geodesic_res_max=resmax)
    pts = {}; excl = {}
    for t in exact:
        good = {s: r for s, r in R[t].items() if usable(r)}; excl[t] = len(R[t]) - len(good)
        L = {s: leftovers(r) for s, r in good.items()}
        allD = [np.abs(v['D']).max() for x in L.values() for v in x.values()]
        pts[t] = dict(n=len(good), excluded=excl[t], L=L,
                      maxD=float(max(allD)) if allD else np.nan,
                      maxP4=float(max(abs(v['P4']) for x in L.values() for v in x.values())) if L else np.nan,
                      maxP3=float(max(abs(v['P3']) for x in L.values() for v in x.values())) if L else np.nan,
                      one_sided=int(max(r['out'][e][b]['one'] for r in good.values() for e in r['out'] for b in ('curved', 'flat'))) if good else 0,
                      dropped=int(sum(r['out'][e][b]['dropped'] for r in good.values() for e in r['out'] for b in ('curved', 'flat'))),
                      cpu_s=float(np.mean([r['cpu_s'] for r in R[t].values()])))
    ok['G2'] = all(pts[t]['excluded'] <= 1 and pts[t]['n'] >= 2 for t in exact)
    res['G2'] = {t: dict(n=pts[t]['n'], excluded=pts[t]['excluded']) for t in exact}
    T = ('T4', 'T5', 'T6', 'T4e5'); Z = ('Z4', 'Z5', 'Z6')
    ok['F1'] = all(pts[t]['maxD'] <= 1e-6 and pts[t]['maxP4'] <= 1e-6 and pts[t]['maxP3'] <= 1e-6 for t in T)
    ok['F2'] = all(pts[t]['maxD'] <= 1e-4 and pts[t]['maxP4'] <= 2e-6 and pts[t]['maxP3'] <= 2e-6 for t in Z)
    ratios = []
    for s, x48 in pts['Z4n48']['L'].items():
        if s in pts['Z4']['L']:
            x24 = pts['Z4']['L'][s]
            ratios.append(float(np.mean([np.abs(x24[e]['D']).mean() / np.abs(x48[e]['D']).mean() for e in x48])))
    ok['F3'] = len(ratios) >= 2 and all(8 <= q <= 32 for q in ratios)
    rho = max(pts['T4']['maxP4'], pts['Z4']['maxP4']) / TT_CONT_L4
    ok['F4'] = rho <= 1e-3
    old = [np.abs(v['D']).mean() for r in R['C4old'].values() if r.get('out') for v in leftovers(r).values()]
    ok['C1'] = len(old) >= 2 and float(np.mean(old)) >= 0.05
    res.update(F1={t: dict(maxD=pts[t]['maxD'], maxP4=pts[t]['maxP4'], maxP3=pts[t]['maxP3']) for t in T},
               F2={t: dict(maxD=pts[t]['maxD'], maxP4=pts[t]['maxP4'], maxP3=pts[t]['maxP3']) for t in Z},
               F3=dict(ratios=ratios), F4=dict(rho=rho), C1=dict(old_mean_abs_D=float(np.mean(old)) if old else None),
               readings={t: dict(one_sided_max=pts[t]['one_sided'], dropped=pts[t]['dropped'], cpu_s_mean=pts[t]['cpu_s']) for t in exact},
               core_h=sum(r['cpu_s'] for t in R for r in R[t].values()) / 3600, verdicts=ok)
    out = Path(os.environ.get('GC141_OUT', ROOT / 'results/EX-GC141/EX-GC141_results.json')); out.write_text(json.dumps(res, indent=1, default=float) + '\n')
    for k, v in ok.items(): print(k, 'pass' if v else 'FAIL')
    print(json.dumps({k: res[k] for k in ('F1', 'F2', 'F3', 'F4', 'C1')}, indent=1, default=float))


if __name__ == '__main__':
    main()

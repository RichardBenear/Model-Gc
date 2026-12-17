"""EX-GC152 scorer (frozen with spec/EX-GC152_plan.md).  CVM, our construction."""
import json, glob, sys
from pathlib import Path
import numpy as np
ROOT = Path(__file__).resolve().parents[1]; OUT = ROOT / 'results/EX-GC152'; sys.path.insert(0, str(ROOT / 'src'))
import exgc152_run as X
SIG = (('cos2', 1), ('sin2', 1), ('cos1', -1), ('sin1', -1)); D_EH1 = -1.198; NB = 20000


def D_of(o, s): return sum(sg * X.rung(o['ch'][c]['flav'], s) for c, sg in SIG)


def ms(x): x = np.asarray(x, float); return float(x.mean()), float(x.std(ddof=1) / np.sqrt(len(x)))


def main():
    R = {t: [json.loads(Path(p).read_text()) for p in sorted(glob.glob(str(OUT / f'records/D_L8_{t}_s*_p1.json')))] for t in ('P', 'H085')}
    T = {t: np.array([[D_of(r['out'], s) for s in X.SCALES] for r in R[t]]) for t in R}      # (samples, scales)
    res = dict(n={t: len(R[t]) for t in R}, scales=list(X.SCALES), D_EH=[D_EH1 * s * s for s in X.SCALES])
    for t in T:
        res[t] = {str(s): dict(zip(('mean', 'se'), ms(T[t][:, i]))) | dict(over_EH=float(T[t][:, i].mean() / (D_EH1 * s * s))) for i, s in enumerate(X.SCALES)}
    g = T['P'].mean(0) - T['H085'].mean(0); res['gap'] = dict(zip(map(str, X.SCALES), g.tolist()))
    res['gap_se'] = dict(zip(map(str, X.SCALES), np.hypot(T['P'].std(0, ddof=1) / np.sqrt(len(T['P'])), T['H085'].std(0, ddof=1) / np.sqrt(len(T['H085']))).tolist()))
    i25, i1 = X.SCALES.index(0.25), X.SCALES.index(1.0); r = g[i25] / g[i1]
    rng = np.random.default_rng(152); rb = np.empty(NB)
    for b in range(NB):
        gb = T['P'][rng.integers(0, len(T['P']), len(T['P']))].mean(0) - T['H085'][rng.integers(0, len(T['H085']), len(T['H085']))].mean(0)
        rb[b] = gb[i25] / gb[i1]
    lo, hi = np.quantile(rb, [0.00135, 0.99865]); res['ratio'] = dict(r=float(r), lo=float(lo), hi=float(hi), einstein=1 / 16)
    res['M1_gap_fades_faster_than_EH'] = 'PASS' if hi < 1 / 16 else 'FAIL'
    res['M2_gap_grows_relative_to_EH'] = 'PASS' if lo > 1 / 16 else 'FAIL'
    mP, sP = res['P']['0.25']['mean'], res['P']['0.25']['se']
    res['M3_EH_sign_random_lightest'] = 'PASS' if mP <= -3 * sP else 'FAIL'
    res['decision'] = ('gap is a cell-scale artefact that fades with lighter regulators: plan the light-regulator regime at larger boxes'
                       if res['M1_gap_fades_faster_than_EH'] == 'PASS' else
                       'lighter regulators make the substrate dependence worse relative to EH: the regulator scale does not fix it'
                       if res['M2_gap_grows_relative_to_EH'] == 'PASS' else
                       'substrate dependence scales like the Einstein term: induced G depends on point statistics at all tested regulator scales')
    # check C0: s = 1 rung reproduces EX-GC149
    dev = []
    for t in R:
        for rr in R[t]:
            f = ROOT / 'results/EX-GC149/records' / f'D_L8_{t}_s{rr["job"][1]:03d}_p1.json'
            if f.exists(): dev.append(abs(D_of(rr['out'], 1.0) - json.loads(f.read_text())['out']['D']))
    res['C0_reproduces_EX-GC149'] = dict(n=len(dev), max_abs_diff=float(max(dev)) if dev else None, pass_=bool(dev) and max(dev) < 1e-6)
    res['cpu_h'] = float(sum(r['cpu_s'] for t in R for r in R[t]) / 3600)
    (OUT / 'scores.json').write_text(json.dumps(res, indent=1) + '\n'); print(json.dumps(res, indent=1))


if __name__ == '__main__': main()

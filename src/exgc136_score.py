"""EX-GC136 scorer (forecasts frozen in spec/EX-GC136_plan.md) -> results/EX-GC136/EX-GC136_results.json."""
import json, sys
from pathlib import Path
import numpy as np, mpmath as mp
ROOT = Path(__file__).resolve().parents[1]; OUT = ROOT / 'results/EX-GC136'; REC = OUT / 'records'
PV = [(0.0, 1.0), (0.6, -1.8), (0.9, 0.8)]
EXACT = np.repeat([1.0, 2.0, 3.0], [4, 8, 12])


def lnZ(t):
    tau = 1j * t; q = mp.exp(1j * mp.pi * tau); th3 = mp.jtheta(3, 0, q); eta = mp.exp(1j * mp.pi * tau / 12) * mp.qp(mp.exp(2j * mp.pi * tau))
    return float(2 * mp.log(abs(th3 / eta)))


def univ(e): return lnZ(float(mp.e ** (-2 * e))) - lnZ(1.0)


def Fbal(F, e): return sum(c * F[str(e)][str(m)] for m, c in PV)


def score(rec=REC, out=OUT):
    R = [json.loads(p.read_text()) for p in sorted(rec.glob('*.json'))]; res = dict(gates={}, sphere={}, torus={}, scores={})
    g = [r for r in R if r['kind'] == 'gate']
    if g:
        g = g[0]; res['gates'] = dict(antiherm=g['antiherm'], gauge_sphere=g['gauge_sphere'], gauge_torus=g['gauge_torus'], free_ratio=g['free_ratio'],
                                      G1=bool(g['antiherm'] <= 1e-12 and g['gauge_sphere'] <= 1e-9 and g['gauge_torus'] <= 1e-9),
                                      G2=bool(max(abs(x - 1) for x in g['free_ratio']) <= 0.03))
    for N in (1000, 4000, 16000):
        rs = [r for r in R if r['kind'] == 'sph' and r['a'] == N]
        if not rs: continue
        err = [float(np.mean(np.abs(np.array(r['wilson'][:24]) / EXACT - 1))) for r in rs]
        nlow = [int(sum(x < 0.5 for x in r['naive'])) for r in rs]
        res['sphere'][N] = dict(err=err, err_mean=float(np.mean(err)), naive_below_0p5=nlow, wilson_first=[r['wilson'][:24] for r in rs][0])
    sph = res['sphere']
    if len(sph) == 3:
        res['scores']['S1'] = bool(all(e <= 0.01 for N in sph for e in sph[N]['err']))
        res['scores']['S2'] = bool(sph[16000]['err_mean'] <= 0.5 * sph[1000]['err_mean'])
        res['scores']['S3'] = bool(all(n >= 8 for N in sph for n in sph[N]['naive_below_0p5']))
    U = {e: univ(e) for e in (0.15, 0.3)}; res['universal'] = U
    for L in (24, 32):
        rs = [r for r in R if r['kind'] == 'tor' and r['a'] == L]
        if not rs: continue
        T = {}
        for e in (0.15, 0.3):
            d = np.array([0.5 * (Fbal(r['F'], e) + Fbal(r['F'], -e)) - Fbal(r['F'], 0.0) for r in rs])
            asym = np.array([Fbal(r['F'], e) - Fbal(r['F'], -e) for r in rs])
            ph = np.array([0.5 * (r['F'][str(e)]['0.0'] + r['F'][str(-e)]['0.0']) - r['F']['0.0']['0.0'] for r in rs])
            se = float(d.std(ddof=1) / np.sqrt(len(d))); dev = float(d.mean() - U[e])
            T[e] = dict(n=len(d), mean=float(d.mean()), se=se, sd=float(d.std(ddof=1)), dev=dev, z=dev / se, asym_mean=float(asym.mean()), asym_se=float(asym.std(ddof=1) / np.sqrt(len(d))),
                        phys_only_mean=float(ph.mean()), phys_only_se=float(ph.std(ddof=1) / np.sqrt(len(d))),
                        verdict='unresolved' if se > 0.03 else ('pass' if abs(dev) <= 3 * se else 'FAIL'))
        reg = [r for r in R if r['kind'] == 'reg' and r['a'] == L]
        if reg:
            F = reg[0]['F']; T['regular'] = {e: dict(mean=0.5 * (Fbal(F, e) + Fbal(F, -e)) - Fbal(F, 0.0), dev=0.5 * (Fbal(F, e) + Fbal(F, -e)) - Fbal(F, 0.0) - U[e],
                                                    plus=Fbal(F, e) - Fbal(F, 0.0), minus=Fbal(F, -e) - Fbal(F, 0.0)) for e in (0.15, 0.3)}
        res['torus'][L] = T
    t = res['torus']
    if 24 in t and 32 in t:
        v = [t[L][e]['verdict'] for L in (24, 32) for e in (0.15, 0.3)]
        res['scores']['T1'] = 'FAIL' if 'FAIL' in v else ('unresolved' if 'unresolved' in v else 'pass'); res['scores']['T1_points'] = v
        if 'regular' in t[24] and 'regular' in t[32]:
            d24, d32 = abs(t[24]['regular'][0.3]['dev']), abs(t[32]['regular'][0.3]['dev']); ratio = d32 / d24
            res['scores']['T2'] = bool(1.4 <= ratio <= 2.2 and d32 >= 5 * t[32][0.3]['se']); res['scores']['T2_ratio'] = ratio
    json.dump(res, open(out / 'EX-GC136_results.json', 'w'), indent=1, default=str); return res


if __name__ == '__main__':
    print(json.dumps(score(), indent=1, default=str)[:4000])

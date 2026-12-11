"""EX-GC137 Stage A scorer (forecasts frozen in spec/EX-GC137_plan.md) -> results/EX-GC137/EX-GC137_results.json."""
import json, sys
from pathlib import Path
import numpy as np
ROOT = Path(__file__).resolve().parents[1]; sys.path.insert(0, str(ROOT / 'src'))
import exgc137 as G
OUT = ROOT / 'results/EX-GC137'; REC = OUT / 'records'
PV = [(0.0, 1.0), (0.6, -1.8), (0.9, 0.8)]; E = 0.3


def Fb(F, e): return sum(c * F[str(e)][str(m)] for m, c in PV)
def target(L): return sum(c * (G.cont_F(G.strainB(L, E), m) - G.cont_F(G.strainB(L, 0), m)) for m, c in PV)
def grid(L): return sum(c * (G.grid_fourier(L, E, m) - G.grid_fourier(L, 0, m)) for m, c in PV)


def score():
    R = [json.loads(p.read_text()) for p in sorted(REC.glob('*.json'))]; res = dict(gates={}, spectrum={}, strain={}, scores={}, readings={})
    tor = [r for r in R if r['kind'] == 'tor']
    g = [r for r in R if r['kind'] == 'gate'][0]
    vmax = max([g['volerr'], g['Verr']] + [max(d['volerr'], d['Verr']) for r in tor for d in r['diag'].values()])
    zmax = max([g['zero_star']] + [d['zero_star'] for r in tor for d in r['diag'].values()])
    res['gates'] = dict(**{k: g[k] for k in ('antiherm', 'gauge', 'dense', 'grid_fourier', 'image_conv')}, vol_max=vmax, zero_star_max=zmax)
    res['scores']['G1'] = bool(g['antiherm'] <= 1e-12 and g['gauge'] <= 1e-8 and g['dense'] <= 1e-8 and vmax <= 1e-9 and g['grid_fourier'] <= 1e-8 and g['image_conv'] <= 1e-6)
    res['scores']['G2'] = bool(zmax <= 1e-3)
    sp_ = [r for r in R if r['kind'] == 'spec']; s1 = []; s2 = []
    for r in sp_:
        w = np.array(r['wilson']); nv = np.array(r['naive']); p0 = r['p0']
        ratio = float(w[:64].mean() / p0); nn = int((nv < 0.5 * p0).sum()); nw = int((w < 0.5 * p0).sum())
        res['spectrum'][r['s']] = dict(wilson_ratio=ratio, wilson_min_ratio=float(w[0] / p0), naive_below=nn, wilson_below=nw, naive_min_ratio=float(nv[0] / p0))
        s1.append(0.8 <= ratio <= 1.4); s2.append(nn >= 8 and nw == 0)
    res['scores']['S1'] = bool(s1 and all(s1)); res['scores']['S2'] = bool(s2 and all(s2))
    D = {}
    for L in (4, 5, 6):
        d = np.array([0.5 * (Fb(r['F'], E) + Fb(r['F'], -E)) - Fb(r['F'], 0.0) for r in tor if r['L'] == L])
        if not len(d): continue
        t, gr = target(L), grid(L); se = float(d.std(ddof=1) / np.sqrt(len(d)))
        D[L] = (float(d.mean()), se)
        res['strain'][L] = dict(n=len(d), mean=float(d.mean()), se=se, sd=float(d.std(ddof=1)), target=t, grid=gr, ratio=float(d.mean() / t),
                                ratio_se=se / t, grid_ratio=float(d.mean() / gr), target_m0=G.cont_F(G.strainB(L, E), 0) - G.cont_F(G.strainB(L, 0), 0))
    if 4 in D and 5 in D:
        a = (D[5][0] - D[4][0]) / (5 ** 4 - 4 ** 4); sa = np.hypot(D[5][1], D[4][1]) / (5 ** 4 - 4 ** 4)
        ag = grid(5) / 5 ** 4
        res['readings']['a'] = dict(a=a, se=sa, z=a / sa, a_grid_L5=ag, a_over_grid=a / ag)
        res['scores']['T1'] = bool(abs(a) <= 8.7e-4 and res['strain'][5]['grid_ratio'] <= 0.1)
        res['scores']['T2'] = bool(all(0.5 <= res['strain'][L]['ratio'] <= 3 for L in (4, 5)))
    res['cpu_core_h'] = sum(r['cpu_s'] for r in R) / 3600
    (OUT / 'EX-GC137_results.json').write_text(json.dumps(res, indent=1)); return res


if __name__ == '__main__':
    print(json.dumps(score(), indent=1))

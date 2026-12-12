"""EX-GC144 scorer (forecasts frozen in spec/EX-GC144_plan.md).  CVM, our construction.
  python src/exgc144_score.py [records_dir] [out_json]
Gamma = (1/2) sum_i c_i W(s m_i): one PV-balanced Dirac-Kahler fermion's -ln Z on a sample of N events.
sd_density = sd(Gamma/N) over samples;  sigma = sd(Gamma)/sqrt(N) (per-event noise);  alpha = 8 pi G sigma (a = 1),
with the continuum induced coupling 1/(16 pi G) = s^2 STr[m^2 ln m^2] / (24 pi^2)  (heat-kernel a1 = -4/3 R per DK)."""
import sys, json, glob, os
from pathlib import Path
import numpy as np
ROOT = Path(__file__).resolve().parents[1]
MS = np.array([1.0, 1.3, 1.6, 1.9]); A = np.vstack([np.ones(4), MS ** 2, MS ** 4]); C = np.r_[1.0, np.linalg.solve(A[:, 1:], -A[:, 0])]
STR2 = float(C @ (MS ** 2 * np.log(MS ** 2)))
EIGHT_PI_G = lambda s: 1.0 / (2.0 * s * s * STR2 / (24 * np.pi ** 2))
NB = 2000; RNG = np.random.default_rng(144)


def gam(r, s):
    W = r['W']; key = lambda m: next(k for k in W if abs(float(k) - s * m) < 1e-6)
    return 0.5 * float(C @ np.array([W[key(m)] for m in MS]))


def load(rec):
    D = {}
    for f in sorted(glob.glob(os.path.join(rec, '*.json'))):
        r = json.load(open(f))
        if 'W' in r and 'd' in r: D.setdefault((r['d'], r['L']), []).append(r)
    return D


def stats(rs, s):
    g = np.array([gam(r, s) for r in rs]); N = rs[0]['N']
    assert all(r['N'] == N for r in rs)
    bs = np.array([np.std(RNG.choice(g, len(g)), ddof=1) for _ in range(NB)])
    sd = g.std(ddof=1)
    return dict(n=len(g), N=N, mean_density=float(g.mean() / N), sd_density=float(sd / N), sigma=float(sd / np.sqrt(N)),
                sigma_se=float(bs.std() / np.sqrt(N)), boot_sd=bs, g=g)


def slope(pts):
    """least squares of ln sd_density on ln N; bootstrap SE (samples resampled within each point)."""
    x = np.log([p['N'] for p in pts]); y = np.log([p['sd_density'] for p in pts]); p0 = np.polyfit(x, y, 1)[0]
    ok = [b for b in range(NB) if all(p['boot_sd'][b] > 0 for p in pts)]      # skip degenerate resamples
    bsl = [np.polyfit(x, np.log([p['boot_sd'][b] / p['N'] for p in pts]), 1)[0] for b in ok]
    return float(p0), float(np.std(bsl))


def main(rec=str(ROOT / 'results/EX-GC144/records'), out=str(ROOT / 'results/EX-GC144/EX-GC144_results.json')):
    D = load(rec); R = dict(points={}, forecasts={}, eight_pi_G={str(s): EIGHT_PI_G(s) for s in (0.5, 1.0, 2.0)}, STr_m2lnm2=STR2)
    S = {}
    for (d, L), rs in sorted(D.items()):
        for s in ((0.5, 1.0, 2.0) if d == 3 else (1.0, 2.0)):
            st = stats(rs, s); S[(d, L, s)] = st
            g = st['g']; z = (g - g.mean()) / g.std(ddof=1)
            R['points'][f"d{d}_L{L}_s{s}"] = {k: v for k, v in st.items() if k not in ('boot_sd', 'g')} | dict(
                skew=float(np.mean(z ** 3)), exkurt=float(np.mean(z ** 4) - 3), max_absz=float(np.abs(z).max()),
                alpha=(EIGHT_PI_G(s) * st['sigma'] if d == 4 else None))
    F = R['forecasts']
    # F1: 3D exponent of sd(Gamma/N) vs N in [-0.65, -0.35] (s 1, 2 over L 6-16; s 0.5 over L 8-16)
    for s, Ls in ((0.5, (8, 10, 12, 16)), (1.0, (6, 8, 10, 12, 16)), (2.0, (6, 8, 10, 12, 16))):
        pts = [S[(3, L, s)] for L in Ls if (3, L, s) in S]
        if len(pts) >= 3:
            p, se = slope(pts); F[f"F1_s{s}"] = dict(slope=p, se=se, Ls=[q['N'] for q in pts], window=[-0.65, -0.35],
                                                     score='pass' if -0.65 <= p <= -0.35 else 'FAIL')
    # F2: 4D, s 2: sigma(L4)/sigma(L3) in [0.75, 1.33]; s 1 reported only (L3 box ~3 correlation lengths)
    for s in (1.0, 2.0):
        if (4, 3, s) in S and (4, 4, s) in S:
            a, b = S[(4, 4, s)], S[(4, 3, s)]; rr = a['sigma'] / b['sigma']
            bse = float(rr * np.hypot(a['sigma_se'] / a['sigma'], b['sigma_se'] / b['sigma']))
            F[f"F2_s{s}"] = dict(ratio=rr, se=bse, window=[0.75, 1.33],
                                 score=('pass' if 0.75 <= rr <= 1.33 else 'FAIL') if s == 2.0 else 'reported')
    # F3: alpha(s 1) at 4D L4 in [0.7, 6];  F4: alpha(2)/alpha(1) at 4D L4 in [1.5, 5]
    if (4, 4, 1.0) in S:
        a1 = EIGHT_PI_G(1.0) * S[(4, 4, 1.0)]['sigma']; F['F3'] = dict(alpha=a1, se=EIGHT_PI_G(1.0) * S[(4, 4, 1.0)]['sigma_se'],
                                                                     window=[0.7, 6.0], score='pass' if 0.7 <= a1 <= 6 else 'FAIL')
        if (4, 4, 2.0) in S:
            a2 = EIGHT_PI_G(2.0) * S[(4, 4, 2.0)]['sigma']; F['F4'] = dict(ratio=a2 / a1, alpha2=a2, window=[1.5, 5.0],
                                                                         score='pass' if 1.5 <= a2 / a1 <= 5 else 'FAIL')
    # readings: how much of the noise is explained by the sample's own cell counts (n_1..n_d)
    rd = {}
    for (d, L), rs in sorted(D.items()):
        for s in ((1.0,) if d == 3 else (1.0, 2.0)):
            g = np.array([gam(r, s) for r in rs]); X = np.array([r['n'][1:] for r in rs], float)
            X = np.c_[np.ones(len(g)), X - X.mean(0)]; co, *_ = np.linalg.lstsq(X, g, rcond=None); res = g - X @ co
            rd[f"d{d}_L{L}_s{s}"] = dict(R2_counts=float(1 - res.var() / g.var()), n=len(g))
    R['reading_counts'] = rd
    R['cpu_core_h'] = sum(r['cpu_s'] for rs in D.values() for r in rs) / 3600
    json.dump(R, open(out, 'w'), indent=1)
    print(json.dumps(dict(F=F, eight_pi_G=R['eight_pi_G'], core_h=R['cpu_core_h']), indent=1))
    for k, v in R['points'].items(): print(k, {kk: (round(x, 6) if isinstance(x, float) else x) for kk, x in v.items()})


if __name__ == "__main__":
    main(*sys.argv[1:])

"""EX-GC197 scoring against the frozen forecasts (LOG row).  Jackknife over 100 blocks."""
import json
from pathlib import Path
import numpy as np
from exgc197 import MS, H, NB, NF, RAT, EPS, NM, N2, OUT
def J(r): s = np.sqrt(1 + 4 * r * r); return 24 * np.pi * (r * r / 4 / np.pi - r ** 4 / (2 * np.pi * s) * np.log((s + 1) / (s - 1)))      # r = m/k
def jack(f, X): n = len(X); T = X.sum(0); full = f(T / n); v = np.array([f((T - x) / (n - 1)) for x in X]); return full, np.sqrt((n - 1) / n * ((v - v.mean(0)) ** 2).sum(0))
def main():
    z = np.load(OUT / 'flat.npz'); C, Pi = z['C'], z['Pi']; ks = 2 * np.pi * np.arange(4) / np.sqrt(NF); V = {}
    kap = lambda c: np.log(np.abs(c[..., :-2])) - 2 * np.log(np.abs(c[..., 1:-1])) + np.log(np.abs(c[..., 2:])); k0, ks_ = jack(kap, C)               # index i <-> t = (i+1) H
    ts = (np.arange(NB - 2) + 1) * H; zs = k0 / ks_; sh = ts <= 1.5; lo = (ts >= 4) & (ts <= 10)
    V['G1'] = dict(kappa_short=k0[:, :, sh].tolist(), z=zs[:, :, sh].tolist(), ok=bool((zs[:, :, sh].min(-1) < -5).all()))
    ix = np.rint((np.array([2, 4, 6])[:, None] + np.array([2, 4, 6])) / H).astype(int); mn = lambda c: np.linalg.eigvalsh(c[:, :, ix])[..., 0]; e0, es = jack(mn, C)
    V['G2'] = dict(min_kappa_z=zs[:, :, lo].min(-1).tolist(), min_kappa=k0[:, :, lo].min(-1).tolist(), kappa_se_t4=ks_[:, :, ts == 4][..., 0].tolist(), eig=e0.tolist(), eig_z=(e0 / es).tolist(), n_tests=int(zs[:, :, lo].size + e0.size), ok=bool(zs[:, :, lo].min() >= -3.5 and (e0 / es).min() >= -3.5))
    E, Es = jack(lambda c: np.log(c[..., 8] / c[..., 16]) / 4, C); ex = np.sqrt(ks ** 2 + np.array(MS)[:, None] ** 2); V['G3'] = dict(E=E.tolist(), se=Es.tolist(), ratio=(E / ex).tolist(), ok=bool((np.abs(E / ex - 1) < .03).all()))
    f = lambda p: 24 * np.pi * np.array(MS)[:, None] ** 4 * (p[:, :1] - p[:, 1:]) / ks[1:] ** 2; j0, js = jack(f, Pi); jt = J(np.array(MS)[:, None] / ks[1:]); V['G4'] = dict(J_net=j0.tolist(), se=js.tolist(), J=jt.tolist(), ok=bool((np.abs(j0 - jt) < .1 * jt + 3 * js).all()))
    d = np.load(OUT / 'mass.npz')['d'].astype(float); T = -np.pi * N2 ** 2 * EPS ** 2 / 12; X = d[:, 5:]; S = len(d); rows = []
    for q, r in enumerate((0.,) + RAT):
        y = d[:, q]; b = np.linalg.lstsq(X - X.mean(0), y - y.mean(), rcond=None)[0]; w = y - X @ b; tg = 1 - J(r) if r else 1.; rows.append(dict(m_over_k=r, c=w.mean() / T, se=w.std(ddof=7) / S ** .5 / abs(T), target=float(tg), raw=y.mean() / T, raw_se=y.std() / S ** .5 / abs(T)))
    df = d[:, 0:1] - d[:, 1:5]; b = [np.linalg.lstsq(X - X.mean(0), y - y.mean(), rcond=None)[0] for y in df.T]
    V['G5'] = dict(rows=rows, meanX_z=(X.mean(0) / X.std(0) * S ** .5).tolist(), raw_difference_c0_minus_cm=[(y.mean() / T, y.std() / S ** .5 / abs(T)) for y in df.T], ok=bool(all(abs(x['c'] - x['target']) < .08 + 3 * x['se'] for x in rows[1:])))
    V['GATE'] = bool(V['G2']['ok'] and V['G3']['ok'] and V['G5']['ok']); (OUT / 'EX-GC197_score.json').write_text(json.dumps(V, indent=1))
    np.set_printoptions(precision=4, suppress=True, linewidth=170)
    for g, v in V.items():
        print(g, v if not isinstance(v, dict) else '')
        if isinstance(v, dict):
            for a, b in v.items(): print('   ', a, np.array(b) if isinstance(b, list) and not isinstance(b[0], dict) else b if not isinstance(b, list) else '');
            if 'rows' in v: [print('      ', {i: round(float(j), 4) for i, j in x.items()}) for x in v['rows']]
if __name__ == '__main__': main()

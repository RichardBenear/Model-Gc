"""EX-GC158 scorer (frozen with spec/EX-GC158_plan.md): long-wave coefficient of D on the fine (F) and coarse (C)
regular lattices vs the continuum on the same torus (transverse 2).  D = 2 [Pi(2) - Pi(1)], Pi(n) from
block-by-block differences (math.fsum); even part (D(+m) + D(-m))/2; regulator weights (1, -2, 9/7, -2/7).
R(L) = D / D_EH(L), D_EH = 6 Lt^3 (2 pi)^2 / L x C_EH (physical units, C_EH = -7.9e-5); fit R = r0 + r1 k^2,
k = 2 pi / L, over physical L = 8, 16, 32.  CVM, our construction."""
import json, glob, os, sys, math
from pathlib import Path
import numpy as np
ROOT = Path(__file__).resolve().parents[1]; sys.path.insert(0, str(ROOT / 'src'))
OUT = Path(os.environ.get('GC158_OUT', ROOT / 'results/EX-GC158'))
W = [1, -2, 9 / 7, -2 / 7]; BASE = [0.3, 0.6, 0.9, 1.2]; DL = 0.01; LT_PHYS = 2.0
CONF = {'F64': (8, 2), 'F128': (8, 4), 'F256': (8, 8), 'C32': (4, 1), 'C64': (4, 1), 'C128': (4, 1), 'C256': (4, 1)}   # 1/a, chunks
deh = lambda Lp, Lt=LT_PHYS: 6 * Lt ** 3 * (2 * np.pi) ** 2 / Lp * -7.9e-5


def load(name):
    R = {}
    for f in glob.glob(str(OUT / f'records/{name}_*.json')):
        r = json.loads(Path(f).read_text()); assert r['nrisky'] == 0 and r['incomplete'] == 0
        R[(r['task'][1], r['task'][3])] = r
    assert len(R) == 3 * CONF[name][1], (name, len(R))
    return R


def pi(R, ch, m, nch):
    t = []
    for k in range(nch):
        p, c = R[(ch, k)], R[('flat', k)]
        t += [w * 2 * (a - z) / DL ** 2 for w, a, z in zip(c['block_weight'], p['block_logdet'][m], c['block_logdet'][m])]
    return math.fsum(t)


def even(name):
    R = load(name); inv, nch = CONF[name]; out = {}
    for sgn, lab in ((1, 'plus'), (-1, 'minus')):
        out[lab] = math.fsum(w * 2 * (pi(R, 'cos2', str(round(sgn * m / inv, 6)), nch) - pi(R, 'cos1', str(round(sgn * m / inv, 6)), nch))
                             for w, m in zip(W, BASE))
    out['even'] = (out['plus'] + out['minus']) / 2; return out


def cont(T, Lp, Lt=2.0, s=1.0, Lam=8.0, zf=6.0):
    d = T[f'L{float(Lp)}_Lt{float(Lt)}_s{s}_Lam{Lam}_z{zf}']; return sum(w * d[str(m)] for w, m in zip(W, BASE))


def fit(Ls, Rs):
    k2 = np.array([(2 * np.pi / L) ** 2 for L in Ls]); A = np.vstack([np.ones_like(k2), k2]).T
    return np.linalg.lstsq(A, np.array(Rs), rcond=None)[0].tolist()          # exact for 2 points, least squares for 3


def main():
    T = json.loads((OUT / 'targets.json').read_text()); res = dict(F={}, C={}, cont={})
    for Lp in (8, 16, 32, 64): res['cont'][str(Lp)] = dict(D=cont(T, Lp), D_EH=deh(Lp), R=cont(T, Lp) / deh(Lp))
    for name, (inv, _) in CONF.items():
        Lp = int(name[1:]) // inv; e = even(name); c = res['cont'][str(Lp)]
        res[name[0]][str(Lp)] = e | dict(R=e['even'] / deh(Lp), dev_over_EH=(e['even'] - c['D']) / abs(deh(Lp)))
    Ls = (8, 16, 32)
    rc = fit(Ls, [res['cont'][str(L)]['R'] for L in Ls]); rf = fit(Ls, [res['F'][str(L)]['R'] for L in Ls]); rC = fit(Ls, [res['C'][str(L)]['R'] for L in Ls])
    res |= dict(fit_cont=rc, fit_F=rf, fit_C=rC)
    res['E1_fine_matches_continuum'] = 'PASS' if all(abs(res['F'][str(L)]['dev_over_EH']) <= 0.05 for L in Ls) else 'FAIL'
    res['E2_fine_coefficient'] = 'PASS' if abs(rf[0] - rc[0]) <= 0.05 else 'FAIL'
    res['E3_refinement_converges'] = 'PASS' if abs(rf[0] - rc[0]) <= 0.5 * abs(rC[0] - rc[0]) else 'FAIL'
    ok = all(res[k] == 'PASS' for k in ('E1_fine_matches_continuum', 'E2_fine_coefficient', 'E3_refinement_converges'))
    res['decision'] = ('the lattice reproduces the continuum long-wave coefficient on this torus at two spacings; the Einstein value itself '
                       'needs a transverse box >> 1/m (continuum readings), out of reach of this solver' if ok else
                       'the lattice does not reproduce the continuum long-wave coefficient at this spacing: report which rule failed')
    res['cpu_h'] = sum(json.loads(l)['cpu_s'] for l in (OUT / 'ledger.jsonl').read_text().splitlines() if l.strip()) / 3600
    (OUT / 'scores.json').write_text(json.dumps(res, indent=1) + '\n'); print(json.dumps(res, indent=1))


if __name__ == '__main__': main()

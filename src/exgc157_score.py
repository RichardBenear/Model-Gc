"""EX-GC157 scorer (frozen with spec/EX-GC157_plan.md): even part of D on the half physical box (4 x 2^3) at spacing
a = 1/2, 1/4, 1/8, 1/16, second differences taken block by block (math.fsum), extrapolated to a = 0.
CVM, our construction."""
import json, glob, os, sys, math
from pathlib import Path
import numpy as np
ROOT = Path(__file__).resolve().parents[1]; sys.path.insert(0, str(ROOT / 'src'))
OUT = Path(os.environ.get('GC157_OUT', ROOT / 'results/EX-GC157'))
W = [1, -2, 9 / 7, -2 / 7]; BASE = [0.3, 0.6, 0.9, 1.2]; DL = 0.01
CONF = {'B2': 2, 'B4': 4, 'B8': 8, 'B16': 16}; NCH = {'B2': 1, 'B4': 1, 'B8': 2, 'B16': 7}
DEH = 6 * 2 ** 3 * (2 * np.pi) ** 2 / 4 * -7.9e-5          # long-wave Einstein size of the 4 x 2^3 box (-0.0374)


def load(name):
    R = {}
    for f in glob.glob(str(OUT / f'records/{name}_*.json')):
        r = json.loads(Path(f).read_text()); assert r['nrisky'] == 0 and r['incomplete'] == 0
        R[(r['task'][1], r['task'][2], r['task'][3])] = r
    assert len(R) == 9 * NCH[name], (name, len(R))
    return R


def pi_sum(R, ch, m, nch):
    """sum over blocks of w (lnA + lnB - 2 lnC) / DL^2, block by block."""
    terms = []
    for k in range(nch):
        p, q, c = R[(ch, DL, k)], R[(ch, -DL, k)], R[('flat', 0.0, k)]
        for w, a, b, z in zip(c['block_weight'], p['block_logdet'][m], q['block_logdet'][m], c['block_logdet'][m]):
            terms.append(w * ((a - z) + (b - z)) / DL ** 2)
    return math.fsum(terms)


def even(name):
    R = load(name); n = CONF[name]; out = {}
    for sgn, lab in ((1, 'plus'), (-1, 'minus')):
        out[lab] = math.fsum(w * (pi_sum(R, 'cos2', str(round(sgn * m / n, 6)), NCH[name]) + pi_sum(R, 'sin2', str(round(sgn * m / n, 6)), NCH[name])
                                  - pi_sum(R, 'cos1', str(round(sgn * m / n, 6)), NCH[name]) - pi_sum(R, 'sin1', str(round(sgn * m / n, 6)), NCH[name]))
                             for w, m in zip(W, BASE))
    out['even'] = (out['plus'] + out['minus']) / 2; return out


def main():
    T = json.loads((ROOT / 'results/EX-GC157/targets.json').read_text()); tgt = T['target']
    res = dict(target=tgt, D_EH=DEH, by_a={})
    for name, n in CONF.items(): res['by_a'][f'1/{n}'] = even(name) | dict(dev_over_EH=(even(name)['even'] - tgt) / abs(DEH))
    y = np.array([res['by_a'][f'1/{n}']['even'] for n in (4, 8, 16)]); a = np.array([1 / 4, 1 / 8, 1 / 16])
    c3 = np.linalg.solve(np.vander(a, 3, increasing=True), y); d_a2 = (4 * y[2] - y[1]) / 3
    dev = [abs(res['by_a'][f'1/{n}']['even'] - tgt) for n in (2, 4, 8, 16)]
    res |= dict(fit_D0_c1_c2=c3.tolist(), extrap_a2=d_a2, shrink=[dev[i] / dev[i + 1] for i in range(3)])
    tol = 0.05 * abs(DEH)
    res['Q1_extrapolates_to_continuum'] = 'PASS' if abs(c3[0] - tgt) <= tol else 'FAIL'
    res['Q2_a2_order'] = 'PASS' if 3.0 <= res['shrink'][2] <= 5.5 else 'FAIL'
    res['Q3_a2_extrapolation'] = 'PASS' if abs(d_a2 - tgt) <= tol else 'FAIL'
    q1, q2 = res['Q1_extrapolates_to_continuum'] == 'PASS', res['Q2_a2_order'] == 'PASS'
    res['decision'] = ('converges to the continuum at the expected a^2 rate: next, the long-wave (Einstein-coefficient) test at fine spacing'
                       if q1 and q2 else 'converges to the continuum, but not at a clean a^2 rate: report' if q1 else
                       'does not extrapolate to the continuum: next, compare discretisation choices (Wilson term)')
    res['cpu_h'] = sum(json.loads(l)['cpu_s'] for l in (OUT / 'ledger.jsonl').read_text().splitlines() if l.strip()) / 3600
    (OUT / 'scores.json').write_text(json.dumps(res, indent=1) + '\n'); print(json.dumps(res, indent=1))


if __name__ == '__main__': main()

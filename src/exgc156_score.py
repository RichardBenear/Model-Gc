"""EX-GC156 scorer (frozen with spec/EX-GC156_plan.md): even part of D at spacing a = 1/8, joined with EX-GC155's
a = 1, 1/2, 1/4, and extrapolated to a = 0.  CVM, our construction."""
import json, glob, os, sys
from pathlib import Path
import numpy as np
ROOT = Path(__file__).resolve().parents[1]; sys.path.insert(0, str(ROOT / 'src'))
OUT = Path(os.environ.get('GC156_OUT', ROOT / 'results/EX-GC156'))
W = [1, -2, 9 / 7, -2 / 7]; BASE = [0.3, 0.6, 0.9, 1.2]; DL = 0.01; NCH = 7; TARGET_FILE = 'targets_Lam6.0_z6.0.json'
DEH = 6 * 4 ** 3 * (2 * np.pi) ** 2 / 8 * -7.9e-5          # long-wave Einstein size of the S box (-0.1497)


def load():
    R = {}
    for f in glob.glob(str(OUT / 'records/S8_*.json')):
        r = json.loads(Path(f).read_text()); key = (r['task'][0], r['task'][1])
        assert r['nrisky'] == 0 and r['incomplete'] == 0
        acc = R.setdefault(key, {})
        for m, v in r['logdet'].items(): acc[m] = acc.get(m, 0.0) + v
        R.setdefault(('n', key), 0); R[('n', key)] += 1
    for key in [k for k in R if k[0] != 'n']: assert R[('n', key)] == NCH, ('incomplete chunks', key)
    return R


def even(R, masses):
    pi = lambda ch, m: (R[(ch, DL)][m] + R[(ch, -DL)][m] - 2 * R[('flat', 0.0)][m]) / DL ** 2
    D = lambda m: pi('cos2', m) + pi('sin2', m) - pi('cos1', m) - pi('sin1', m)
    dp = sum(w * D(str(round(m, 6))) for w, m in zip(W, masses)); dn = sum(w * D(str(round(-m, 6))) for w, m in zip(W, masses))
    return dict(plus=dp, minus=dn, even=(dp + dn) / 2)


def main():
    T = json.loads((ROOT / 'results/EX-GC155' / TARGET_FILE).read_text())['S']; tgt = sum(w * T[str(m)] for w, m in zip(W, BASE))
    S155 = json.loads((ROOT / 'results/EX-GC155/scores.json').read_text())['S']
    e8 = even(load(), [m / 8 for m in BASE])
    a = np.array([1 / 2, 1 / 4, 1 / 8]); y = np.array([S155['2']['even'], S155['4']['even'], e8['even']])
    c3 = np.linalg.solve(np.vander(a, 3, increasing=True), y)               # y = D0 + c1 a + c2 a^2 (exact, 3 points)
    d_a2 = (4 * y[2] - y[1]) / 3                                            # a^2 only, two finest
    d_a1 = 2 * y[2] - y[1]                                                  # a only, two finest
    dev = [abs(v - tgt) for v in y]; shrink = dev[1] / dev[2] if dev[2] else np.inf
    res = dict(target=tgt, D_EH=DEH, S8=e8, even_by_a={'1': S155['1']['even'], '1/2': y[0], '1/4': y[1], '1/8': y[2]},
               fit_D0_c1_c2=c3.tolist(), extrap_a2=d_a2, extrap_a1=d_a1, dev_1_8_over_EH=dev[2] / abs(DEH), shrink_1_4_to_1_8=shrink)
    res['R1_extrapolates_to_continuum'] = 'PASS' if abs(c3[0] - tgt) <= 0.1 * abs(tgt) else 'FAIL'
    res['R2_close_at_1_8'] = 'PASS' if dev[2] / abs(DEH) <= 0.2 else 'FAIL'
    res['R3_no_stall'] = 'PASS' if shrink >= 1.5 else 'FAIL'
    r1, r3 = res['R1_extrapolates_to_continuum'] == 'PASS', res['R3_no_stall'] == 'PASS'
    res['decision'] = ('converges to the continuum: next, the long-wave (Einstein-coefficient) test at fine spacing' if r1 and r3 else
                       'stalls: a leftover even-in-mass lattice term; next, compare discretisation choices (Wilson term)' if not r3 else
                       'shrinking but toward a value off the continuum: report; next, compare discretisation choices')
    res['cpu_h'] = sum(json.loads(l)['cpu_s'] for l in (OUT / 'ledger.jsonl').read_text().splitlines() if l.strip()) / 3600
    (OUT / 'scores.json').write_text(json.dumps(res, indent=1) + '\n'); print(json.dumps(res, indent=1))


if __name__ == '__main__': main()

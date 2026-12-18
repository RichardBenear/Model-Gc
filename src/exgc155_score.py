"""EX-GC155 scorer (frozen with spec/EX-GC155_plan.md): even part of D = Pi(cos2)+Pi(sin2)-Pi(cos1)-Pi(sin1) on the
regular lattice, regulator weights (1, -2, 9/7, -2/7), against the continuum targets.  CVM, our construction."""
import json, glob, sys
from pathlib import Path
import numpy as np
ROOT = Path(__file__).resolve().parents[1]; sys.path.insert(0, str(ROOT / 'src'))
import exgc155_run as X
OUT = X.OUT; W = [1, -2, 9 / 7, -2 / 7]; C_EH = -7.9e-5; BASE = [0.3, 0.6, 0.9, 1.2]; DL = X.DL


def load(n):
    R = {}
    for f in glob.glob(str(OUT / f'records/{n}_*.json')):
        r = json.loads(Path(f).read_text()); R[(r['task'][1], r['task'][2])] = r['logdet']
    return R


def even(R, masses, chans=(('cos2', 1), ('sin2', 1), ('cos1', -1), ('sin1', -1))):
    pi = lambda ch, m: (R[(ch, DL)][m] + R[(ch, -DL)][m] - 2 * R[('flat', 0.0)][m]) / DL ** 2
    D = lambda m: sum(sg * pi(ch, m) for ch, sg in chans)
    dp = sum(w * D(str(m)) for w, m in zip(W, masses)); dn = sum(w * D(str(-m)) for w, m in zip(W, masses))
    return dict(plus=dp, minus=dn, even=(dp + dn) / 2)


def main():
    T = json.loads((OUT / 'targets_Lam6.0_z4.0.json').read_text()); T.update(json.loads((OUT / 'targets_Lam6.0_z6.0.json').read_text()))   # W: Lam 6 z 4; S: Lam 6 z 6
    tgt = lambda b: sum(w * T[b][str(m)] for w, m in zip(W, BASE))
    C154 = json.loads((ROOT / 'results/EX-GC154/summary.json').read_text()); P153 = json.loads((ROOT / 'results/EX-GC153/scores.json').read_text())
    res = {}
    RA = load('A8'); res['A8'] = {}
    for s in (0.25, 0.5, 1.0):
        e = even(RA, [round(m * s, 6) for m in BASE]); c = C154[str(s)]['cont_Lam8']
        res['A8'][str(s)] = e | dict(target=c, ratio=e['even'] / c, poisson_even=P153['P'][str(s)]['even'])
    pu = lambda m: (RA[('uni', DL)][m] + RA[('uni', -DL)][m] - 2 * RA[('flat', 0.0)][m]) / DL ** 2
    res['A8']['uni_even_s1'] = sum(w * (pu(str(m)) + pu(str(-m))) / 2 for w, m in zip(W, BASE))
    pe, ps = P153['P']['1.0']['even']; ae = res['A8']['1.0']['even']
    res['A1_randomness_not_the_cause'] = 'PASS' if abs(ae - pe) <= 0.25 * abs(pe) else 'FAIL'
    res['S'] = {}
    for a in (1, 2, 4):
        try: e = even(load(f'S{a}'), [round(m / a, 6) for m in BASE])
        except KeyError: e = dict(plus=np.nan, minus=np.nan, even=np.nan, missing=True)
        res['S'][str(a)] = e | dict(target=tgt('S'), ratio=e['even'] / tgt('S'))
    # deviation from the continuum in units of the long-wave Einstein size of that box, D_EH = 6 Lt^3 (2 pi)^2 / L x C_EH
    deh = lambda L, Lt: 6 * Lt ** 3 * (2 * np.pi) ** 2 / L * C_EH
    dev = [abs(res['S'][str(a)]['even'] - res['S'][str(a)]['target']) / abs(deh(8, 4)) for a in (1, 2, 4)]
    for a, v in zip((1, 2, 4), dev): res['S'][str(a)]['dev_over_EH'] = v
    res['S1_converges'] = 'PASS' if dev[2] <= 0.2 else 'FAIL'
    res['S2_monotone'] = 'PASS' if dev[2] < dev[1] < dev[0] else 'FAIL'
    res['W'] = {'8': res['A8']['1.0'] | dict(target=C154['1.0']['cont_Lam8'])}
    for L in (16, 32, 64):
        try: e = even(load(f'W{L}'), BASE)
        except KeyError: e = dict(plus=np.nan, minus=np.nan, even=np.nan, missing=True)
        res['W'][str(L)] = e | dict(target=tgt(f'W{L}'), ratio=e['even'] / tgt(f'W{L}'))
    for k in res['W']: res['W'][k]['D_EH'] = deh(int(k), 8); res['W'][k]['dev_over_EH'] = abs(res['W'][k]['even'] - res['W'][k]['target']) / abs(deh(int(k), 8))
    dw = [res['W'][k]['dev_over_EH'] for k in ('8', '16', '32', '64')]
    res['W1_converges'] = 'PASS' if dw[3] <= 0.2 else 'FAIL'
    res['W2_monotone'] = 'PASS' if all(dw[i + 1] < dw[i] for i in range(3)) else 'FAIL'
    if np.isnan(dev).any() or np.isnan(dw).any(): res['INCOMPLETE'] = 'records missing; rules not final'
    s1, w1 = res['S1_converges'] == 'PASS', res['W1_converges'] == 'PASS'
    res['decision'] = ('the construction converges to the continuum on a regular lattice (finer spacing and longer waves): '
                       'next, the Einstein regime and the random substrate at matched settings' if s1 and w1 else
                       'converges with finer spacing only: long waves at spacing 1 still off; report' if s1 else
                       'converges with longer waves only: spacing-1 cell-scale terms remain; report' if w1 else
                       'no convergence to the continuum on a regular lattice in this range: the construction (not the randomness) misses the continuum')
    res['cpu_h'] = sum(json.loads(l)['cpu_s'] for l in (OUT / 'ledger.jsonl').read_text().splitlines() if l.strip()) / 3600
    (OUT / 'scores.json').write_text(json.dumps(res, indent=1) + '\n'); print(json.dumps(res, indent=1))


if __name__ == '__main__': main()

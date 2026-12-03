"""EX-GC84 Stage A: separate recomputation (C5) of A1, P1, P2, P2b, P4, P5 from the raw run records, with its own
loops and its own quadrature (composite Simpson where the window has an even number of intervals, trapezoid otherwise),
not the summary's numpy code. Shared dependency: the per-snapshot sums written by exgc84.py / exgc83.snapshot.
Our construction; not LaViolette's Model G and not Chain Theory.

  python src/exgc84_recompute.py
"""
import json
from pathlib import Path
OUT = Path(__file__).resolve().parents[1] / 'results/EX-GC84'


def load(n):
    with open(OUT / f'{n}.json') as f:
        return json.load(f)


def integ(ts, ys):
    n = len(ts) - 1; hh = (ts[-1] - ts[0]) / n
    if n % 2 == 0:
        s = ys[0] + ys[-1] + sum((4 if i % 2 else 2) * ys[i] for i in range(1, n)); return s * hh / 3
    return sum(0.5 * (ys[i] + ys[i + 1]) * (ts[i + 1] - ts[i]) for i in range(n))


def wmean(rows, f, a, b):
    sel = [r for r in rows if a - 1e-9 <= r['t'] <= b + 1e-9]
    return integ([r['t'] for r in sel], [f(r) for r in sel]) / (sel[-1]['t'] - sel[0]['t']), sel


def pos_incr(vals):
    tot = 0.0
    for i in range(1, len(vals)):
        if vals[i] > vals[i - 1]: tot += vals[i] - vals[i - 1]
    return tot


def main():
    pu = load('pulse'); ctl = load('run_r_T4'); out = {}
    e = [r['E_r7.5'] for r in pu['rows']]; t = [r['t'] for r in pu['rows']]; Ei = e[0]
    at6 = [x for x, tt in zip(e, t) if tt <= 6 + 1e-9][-1] / Ei; refl = pos_incr([x for x, tt in zip(e, t) if tt >= 6 - 1e-9]) / Ei
    out['A1'] = dict(at6=at6, reflected=refl, pass_=at6 < 0.05 and refl <= 0.01)
    E0 = ctl['rows'][0]['E']; qe = lambda r, ap: r[ap]['Q'] - r[ap]['E']
    out['P1'] = dict(Ddot=max(abs(r['r6']['Ddot']) for r in ctl['rows']) / E0, dQE=max(abs(qe(r, 'r6') - qe(ctl['rows'][0], 'r6')) for r in ctl['rows']) / E0)
    out['P1']['pass_'] = out['P1']['Ddot'] <= 2e-4 and out['P1']['dQE'] <= 2e-4
    for w in ('c', 'd'):
        R = load(f'run_{w}_T16'); rows = R['rows']; Es = rows[0]['E']; o = {}
        for ap in ('r4', 'r6'):
            cm, _ = wmean(ctl['rows'], lambda r: qe(r, ap), 0, 4); c0 = qe(rows[0], ap) - qe(ctl['rows'][0], ap)
            for wn, (a, b) in (('W1', (0, 8)), ('W2', (8, 16))):
                m, sel = wmean(rows, lambda r: qe(r, ap), a, b)
                rhs = (sel[-1][ap]['D'] - sel[0][ap]['D']) / (b - a) + wmean(rows, lambda r: r[ap]['B'] - r[ap]['K'], a, b)[0] - wmean(rows, lambda r: r[ap]['F'], a, b)[0]
                o[f'{ap}_{wn}'] = dict(C=(m - cm) / abs(c0), P4=(m - rhs) / Es)
        ev = [r['E_r7.5'] for r in rows]; k = 1
        while k < len(ev) - 1 and not (ev[k] <= ev[k - 1] and ev[k] <= ev[k + 1]): k += 1
        c0r6 = abs(qe(rows[0], 'r6') - qe(ctl['rows'][0], 'r6')) / Es
        o['P5'] = dict(returning=pos_incr(ev[k:]) / Es, bound=0.02 * c0r6, t_min=rows[k]['t'])
        o['pass'] = dict(P2=abs(o['r6_W2']['C']) <= 0.2, P2b=abs(o['r4_W2']['C']) <= 0.2,
                         P4=max(abs(o[x]['P4']) for x in o if '_W' in x) <= 2e-4, P5=o['P5']['returning'] <= o['P5']['bound'])
        out[w] = o
    (OUT / 'recompute.json').write_text(json.dumps(out, indent=1) + '\n'); print(json.dumps(out, indent=1))


if __name__ == '__main__':
    main()

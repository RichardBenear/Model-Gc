"""EX-GC84 Stage A summary: scores A1, P1, P2, P2b, P4, P5 and checks C1, C2, C4 from the saved records
(plan spec/EX-GC84_plan.md, Revision 1). Readings (not scored): C_W1, breathing amplitude per window, phase-matched
cycles, remnant. Our construction; not LaViolette's Model G and not Chain Theory. Skyrme reference matter, not Model Gc.

  python src/exgc84_summary.py
"""
import json
from pathlib import Path
import numpy as np
OUT = Path(__file__).resolve().parents[1] / 'results/EX-GC84'
L = lambda n: json.loads((OUT / f'{n}.json').read_text())
W = dict(W1=(0.0, 8.0), W2=(8.0, 16.0))


def series(rows, ap, key):
    return np.array([r[ap][key] for r in rows])


def tmean(t, y, a, b):
    m = (t >= a - 1e-9) & (t <= b + 1e-9); return float(np.trapezoid(y[m], t[m]) / (t[m][-1] - t[m][0]))


def first_min_increments(t, y, t_from=None):
    if t_from is None:   # first local minimum of the series
        k = next((i for i in range(1, len(y) - 1) if y[i] <= y[i - 1] and y[i] <= y[i + 1]), len(y) - 1)
    else:
        k = int(np.searchsorted(t, t_from - 1e-9))
    d = np.diff(y[k:]); return float(d[d > 0].sum()), float(t[k])


def main():
    st = L('states_h0.2_L12'); setup = L('setup'); pu = L('pulse'); ctl = L('run_r_T4')
    runs = {w: L(f'run_{w}_T16') for w in ('c', 'd')}
    E0 = ctl['rows'][0]['E']; res = dict(E_control=E0)
    # A1 absorber test
    t = np.array([r['t'] for r in pu['rows']]); e75 = np.array([r['E_r7.5'] for r in pu['rows']]); Einc = e75[0]
    out6 = float(e75[t <= 6 + 1e-9][-1] / Einc); i6 = int(np.searchsorted(t, 6 - 1e-9))
    first_below = float(t[np.argmax(e75 < 0.05 * Einc)]) if (e75 < 0.05 * Einc).any() else None
    refl, _ = first_min_increments(t, e75, 6.0)
    C2p = max(abs(r['E_box'] + r['damping_work'] - pu['rows'][0]['E_box']) for r in pu['rows'])
    res['A1'] = dict(E_inc=Einc, ratio_at_6=out6, first_below_5pct=first_below, reflected_6_16=refl, reflected_over_Einc=refl / Einc,
                     max_E75_after6_over_Einc=float(e75[i6:].max() / Einc), C2_pulse=C2p / Einc,
                     pass_=bool(out6 < 0.05 and refl <= 0.01 * Einc))
    # P1 control
    tc = np.array([r['t'] for r in ctl['rows']]); qe = series(ctl['rows'], 'r6', 'Q') - series(ctl['rows'], 'r6', 'E')
    dd = series(ctl['rows'], 'r6', 'Ddot')
    res['P1'] = dict(max_abs_Ddot_r6=float(np.abs(dd).max() / E0), max_abs_dQE_r6=float(np.abs(qe - qe[0]).max() / E0),
                     final_dQE_r6=float((qe[-1] - qe[0]) / E0), pass_=bool(np.abs(dd).max() <= 2e-4 * E0 and np.abs(qe - qe[0]).max() <= 2e-4 * E0))
    ctl_mean = {ap: tmean(tc, series(ctl['rows'], ap, 'Q') - series(ctl['rows'], ap, 'E'), 0, 4) for ap in ('r4', 'r6', 'r7.5', 'r9', 'box')}
    ctl_rem = {ap: tmean(tc, -series(ctl['rows'], ap, 'F') + series(ctl['rows'], ap, 'B') - series(ctl['rows'], ap, 'K'), 0, 4) for ap in ('r4', 'r6')}
    res['control_means_over_E'] = dict(QE={k: v / E0 for k, v in ctl_mean.items()}, remnant={k: v / E0 for k, v in ctl_rem.items()})
    # stressed
    for w, R in runs.items():
        rows = R['rows']; t = np.array([r['t'] for r in rows]); Es = rows[0]['E']; o = dict(E=Es, cpu_s=R['cpu_s'])
        for ap in ('r4', 'r6', 'r7.5', 'r9', 'box'):
            q = series(rows, ap, 'Q') - series(rows, ap, 'E'); c0 = q[0] - ctl['rows'][0][ap]['Q'] + ctl['rows'][0][ap]['E']
            a = dict(QE0=q[0] / Es, contrast0=c0 / Es)
            D = series(rows, ap, 'D'); BK = series(rows, ap, 'B') - series(rows, ap, 'K'); F = series(rows, ap, 'F')
            for wn, (ta, tb) in W.items():
                m = (t >= ta - 1e-9) & (t <= tb + 1e-9); mean = tmean(t, q, ta, tb); tau = tb - ta
                Dd = (D[m][-1] - D[m][0]) / tau; bk = tmean(t, BK, ta, tb); ff = tmean(t, F, ta, tb)
                a[wn] = dict(mean_QE=mean / Es, C=(mean - ctl_mean[ap]) / abs(c0), dD_over_tau=Dd / Es, mean_BK=bk / Es, mean_F=ff / Es,
                             P4_resid=(mean - (Dd + bk - ff)) / Es, amp=float(q[m].max() - q[m].min()) / Es,
                             remnant_minus_control=(tmean(t, -F + BK, ta, tb) - ctl_rem.get(ap, np.nan)) / Es if ap in ctl_rem else None)
            o[ap] = a
        e75 = np.array([r['E_r7.5'] for r in rows]); ret, tmin = first_min_increments(t, e75)
        o['P5'] = dict(returning=ret / Es, t_first_min=tmin, bound=0.02 * abs(o['r6']['contrast0']), pass_=bool(ret / Es <= 0.02 * abs(o['r6']['contrast0'])),
                       E75_profile=[(float(x), float(y / Es)) for x, y in zip(t[::10], e75[::10])])
        o['C1'] = max(abs(r[ap]['C1']) for r in rows for ap in ('r4', 'r6', 'r7.5', 'r9', 'box')) / Es
        o['C2'] = max(abs(r['E_box'] + r['damping_work'] - rows[0]['E_box']) for r in rows) / Es
        o['damping_work_T'] = rows[-1]['damping_work'] / Es; o['E_r9_T'] = rows[-1]['E_r9'] / Es; o['E_out9_T'] = rows[-1]['E_out9'] / Es
        o['P2'] = dict(C_W2_r6=o['r6']['W2']['C'], pass_=abs(o['r6']['W2']['C']) <= 0.20)
        o['P2b'] = dict(C_W2_r4=o['r4']['W2']['C'], pass_=abs(o['r4']['W2']['C']) <= 0.20)
        o['P4'] = dict(max_abs=max(abs(o[ap][wn]['P4_resid']) for ap in ('r4', 'r6') for wn in W), pass_=max(abs(o[ap][wn]['P4_resid']) for ap in ('r4', 'r6') for wn in W) <= 2e-4)
        # phase-matched cycles from maxima of D_r6 (reading)
        D6 = series(rows, 'r6', 'D'); mx = []
        for i in range(1, len(D6) - 1):
            if D6[i] >= D6[i - 1] and D6[i] > D6[i + 1]:
                y0, y1, y2 = D6[i - 1:i + 2]; den = y0 - 2 * y1 + y2; s = 0.5 * (y0 - y2) / den if den else 0
                mx.append((float(t[i] + s * (t[1] - t[0])), float(D6[i])))
        mx = [m for m in mx if m[1] - D6.min() >= 1e-3 * Es]
        sel = []
        for m in mx:
            if not sel or m[0] - sel[-1][0] >= 3: sel.append(m)
        o['D_r6_maxima'] = sel
        qe6 = series(rows, 'r6', 'Q') - series(rows, 'r6', 'E'); o['QE_r6_series'] = [(float(x), float(y / Es)) for x, y in zip(t[::5], qe6[::5])]
        o['cycles'] = [dict(t0=a[0], t1=b[0], C=(tmean(t, qe6, a[0], b[0]) - ctl_mean['r6']) / abs(o['r6']['contrast0'] * Es)) for a, b in zip(sel, sel[1:])]
        o['C_W1_vs_W2'] = dict(W1=o['r6']['W1']['C'], W2=o['r6']['W2']['C'], trend='no trend' if abs(abs(o['r6']['W2']['C']) - abs(o['r6']['W1']['C'])) < 0.02 else ('smaller' if abs(o['r6']['W2']['C']) < abs(o['r6']['W1']['C']) else 'larger'))
        res[w] = o
    res['C4'] = abs(st['E_c'] - st['E_d']); res['setup'] = dict(projected_core_h=setup['projected_core_h'], setup_cpu_s=setup['setup_cpu_s'])
    cpu = setup['setup_cpu_s'] + pu['cpu_s'] + ctl['cpu_s'] + sum(R['cpu_s'] for R in runs.values())
    res['core_h'] = cpu / 3600; res['core_h_parts'] = dict(setup=setup['setup_cpu_s'] / 3600, pulse=pu['cpu_s'] / 3600, control=ctl['cpu_s'] / 3600,
                                                          c=runs['c']['cpu_s'] / 3600, d=runs['d']['cpu_s'] / 3600)
    res['E_excess_over_control'] = {w: (runs[w]['rows'][0]['E'] - E0) / runs[w]['rows'][0]['E'] for w in runs}
    (OUT / 'summary.json').write_text(json.dumps(res, indent=1, default=float) + '\n')
    pr = lambda *a: print(*a)
    pr('A1', {k: v for k, v in res['A1'].items()}); pr('P1', res['P1']); pr('control', res['control_means_over_E'])
    for w in ('c', 'd'):
        o = res[w]
        pr(f'--- {w}: P2 {o["P2"]} P2b {o["P2b"]} P4 {o["P4"]} P5 {dict((k, v) for k, v in o["P5"].items() if k != "E75_profile")}')
        for ap in ('r4', 'r6'):
            pr(ap, {k: v for k, v in o[ap].items() if not isinstance(v, dict)}); [pr(' ', wn, o[ap][wn]) for wn in W]
        pr('C1', o['C1'], 'C2', o['C2'], 'damp', o['damping_work_T'], 'Eout9', o['E_out9_T'], 'maxima', o['D_r6_maxima'], 'cycles', o['cycles'])
    pr('C4', res['C4'], 'core_h', res['core_h'])


if __name__ == '__main__':
    main()

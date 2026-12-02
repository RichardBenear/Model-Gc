"""EX-GC83 summary and scores (plan spec/EX-GC83_plan.md, Revision 1)."""
import json
from pathlib import Path
import numpy as np
ROOT = Path(__file__).resolve().parents[1]; OUT = ROOT / 'results/EX-GC83'


def load(h, s):
    return json.loads((OUT / f'run_h{h:g}_{s}.json').read_text())


def trap(y, t):
    return float(np.sum(0.5 * (y[1:] + y[:-1]) * np.diff(t)))


def terms(r, ap):
    S = r['snaps']; t = np.array([x['t'] for x in S]); g = lambda k: np.array([x[ap][k] for x in S])
    E = S[0]['E']; D, Sv, K, B, F, Dd = g('D'), g('S'), g('K'), g('B'), g('F'), g('Ddot')
    pred = D[-1] - D[0] - trap(Sv + K - B, t); intF = trap(F, t)
    return dict(E=E, t=t, F=F, B=B, pred_resid=pred, intF=intF, mismatch=(pred - intF) / E, F0=F[0] / E, S0=Sv[0] / E,
                dF=(F[-1] - F[0]) / E, Ddot_check=trap(Dd, t) - (D[-1] - D[0]), fnorm=g('fnorm'),
                bal=float(np.abs(Dd - (Sv + K - B + F)).max() / E))


def main():
    R = {(h, s): load(h, s) for h in (0.2, 0.15) for s in 'cdr'}
    T = {(h, s, ap): terms(R[h, s], ap) for (h, s) in R for ap in ('box', 'r4', 'r6')}
    out = {}
    out['R1'] = {f'{h:g}': (T[h, 'r', 'box']['F0'] + T[h, 'r', 'box']['S0']) for h in (0.2, 0.15)}
    out['R2'] = {s: T[0.2, s, 'box']['mismatch'] for s in 'cdr'}
    r3 = {}
    for s in 'cd':
        a, b = abs(T[0.2, s, 'box']['dF']), abs(T[0.15, s, 'box']['dF']); r3[s] = dict(h02=a, h015=b, ratio=b / a, scored=a > 1e-3)
    out['R3'] = r3
    out['R4'] = T[0.15, 'r', 'box']['F'][0] / T[0.2, 'r', 'box']['F'][0]
    out['R5'] = {f'{h:g}_{s}_{ap}': T[h, s, ap]['mismatch'] for h in (0.2, 0.15) for s in 'cdr' for ap in ('r4', 'r6')}
    out['R6'] = {f'{h:g}': float(T[h, 'r', 'box']['fnorm'].mean()) for h in (0.2, 0.15)}
    ok = dict(R1=all(abs(v) <= 0.002 for v in out['R1'].values()), R2=all(abs(v) <= 0.002 for v in out['R2'].values()),
              R3=all(x['ratio'] < 1 for x in r3.values() if x['scored']), R4=abs(out['R4'] - 0.60) <= 0.10,
              R5=all(abs(v) <= 1e-3 for v in out['R5'].values()), R6=out['R6']['0.15'] < out['R6']['0.2'])
    # post hoc (not registered): -[F(t) - F(0)] against 82's rho drift at matching times (h = 0.2, box)
    post = {}
    for s in 'cdr':
        rows = json.loads((ROOT / f'results/EX-GC82/run_h0.2_L9.6_{s}_T12.json').read_text())['rows']
        t82 = np.array([x['t'] for x in rows]); Q = np.array([x['q'] for x in rows]); H = np.array([x['H'] for x in rows])
        D = np.array([x['D'] for x in rows]); rho = Q - H - np.gradient(D, t82); E = H[0]
        x = T[0.2, s, 'box']; rr = np.interp(x['t'], t82, rho)
        post[s] = dict(max_abs_diff=float(np.abs(-(x['F'] - x['F'][0]) / E - (rr - rr[0]) / E)[1:-1].max()),
                       minusdF_end=float(-x['dF']), rho82_drift_end=float((rr[-1] - rr[0]) / E))
    checks = dict(C1=max(abs(x[ap]['C1']) for r in R.values() for x in r['snaps'] for ap in ('box', 'r4', 'r6')),
                  C2=max(abs(x[ap]['C2']) for r in R.values() for x in r['snaps'] for ap in ('box', 'r4', 'r6')),
                  C3=max(x.get('C3', 0) for r in R.values() for x in r['snaps']),
                  energy=max(abs(x['E'] - r['snaps'][0]['E']) / r['snaps'][0]['E'] for r in R.values() for x in r['snaps']),
                  Ptot=max(float(np.linalg.norm(x['Ptot'])) for r in R.values() for x in r['snaps']),
                  balance_identity=max(v['bal'] for v in T.values()),
                  Ddot_vs_D=max(abs(v['Ddot_check']) / v['E'] for v in T.values()),
                  core_h=sum(r['cpu_s'] for r in R.values()) / 3600)
    tab = {f'{h:g}_{s}_{ap}': {k: (v.tolist() if isinstance(v, np.ndarray) else v) for k, v in T[h, s, ap].items()} for (h, s, ap) in T}
    res = dict(scores=out, ok=ok, post_hoc_82=post, checks=checks, terms=tab)
    (OUT / 'summary.json').write_text(json.dumps(res, indent=1, default=float) + '\n'); return res


if __name__ == '__main__':
    r = main(); print(json.dumps({k: r[k] for k in ('scores', 'ok', 'post_hoc_82', 'checks')}, indent=1, default=float))

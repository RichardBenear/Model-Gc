"""EX-GC160 scorer: gates G4 and forecasts F1-F4 from records (frozen rules in spec/EX-GC160_plan.md). CVM, our construction.
  python src/exgc160_score.py g4 | score
Extrapolation rule (fixed before production): least-squares even polynomial of degree 8 in q (powers q^0..q^8) to
K(q)/K(0) on the axis points with q <= 0.4, evaluated at q^2 = -kappa^2.
"""
import json, sys
from pathlib import Path
import numpy as np
sys.path.insert(0, str(Path(__file__).resolve().parent))
ROOT = Path(__file__).resolve().parents[1]; OUT = ROOT / 'results/EX-GC160'
KAP = [0.05, 0.10, 0.15, 0.19]


def extrap(q, r, kap=KAP, qmax=0.4, deg=4):
    q = np.asarray(q); r = np.asarray(r); s = q <= qmax + 1e-12
    Acoef = np.vander(q[s] ** 2, deg + 1, increasing=True); c = np.linalg.lstsq(Acoef, r[s], rcond=None)[0]
    return [float(np.polyval(c[::-1], -k * k)) for k in kap]


def cont():
    import importlib.util
    sp = importlib.util.spec_from_file_location('c160', ROOT / 'src/exgc160_cont.py'); m = importlib.util.module_from_spec(sp)
    import contextlib, io
    with contextlib.redirect_stdout(io.StringIO()): sp.loader.exec_module(m)
    return m


def g4():
    m = cont(); q = 2 * np.pi * np.arange(65) / 128; r = m.K(q ** 2) / m.K(0.0)
    ex = extrap(q, r); exact = [float(m.K(-k * k) / m.K(0.0)) for k in KAP]
    d = dict(kappa=KAP, extrapolated=ex, exact=exact, maxdev=max(abs(a - b) for a, b in zip(ex, exact)))
    d['pass'] = d['maxdev'] <= 0.02; return d


def score():
    m = cont(); rec = lambda n: json.loads((OUT / 'records' / n).read_text())
    A = rec('axis_L128_Lt12.json'); q = np.array(A['q']); Kl, Kt = (np.array(k) for k in A['K'])
    h = len(q) // 2 + 1; q, Kl, Kt = q[:h], Kl[:h], Kt[:h]
    rL, rT = Kl / Kl[0], Kt / Kt[0]
    out = dict(K0_L=float(Kl[0]), K0_T=float(Kt[0]))
    out['F1'] = dict(minK_L=float(Kl[1:].min()), minK_T=float(Kt[1:].min()), pass_=bool(Kl[1:].min() > 0 and Kt[1:].min() > 0))
    f2 = {}
    for qq in (0.2, 0.4):
        cT = float(m.K(qq * qq) / m.K(0.0)); cL = float(m.KL(qq * qq) / m.KL(0.0))
        lT = float(np.interp(qq, q, rT)); lL = float(np.interp(qq, q, rL))
        f2[str(qq)] = dict(lat_T=lT, cont_T=cT, lat_L=lL, cont_L=cL, pass_=abs(lT - cT) <= 0.05 and abs(lL - cL) <= 0.05)
    out['F2'] = dict(points=f2, pass_=all(v['pass_'] for v in f2.values()))
    ex = extrap(q, rT); out['F3'] = dict(kappa=KAP, extrapolated_T=ex, pass_=bool(min(ex) >= 0.5))
    i = int(np.argmin(rT)); out['F4'] = dict(min_ratio_T=float(rT[i]), at_q=float(q[i]), pass_=bool(rT[i] <= 0.125))
    j = np.where(rT <= 0.125)[0]; out['F4']['first_q_at_or_below_1_8'] = float(q[j[0]]) if len(j) else None
    out['axis_curve'] = dict(q=q.tolist(), ratio_L=rL.tolist(), ratio_T=rT.tolist(),
                             cont_T=(m.K(q ** 2) / m.K(0.0)).tolist(), cont_L=(m.KL(q ** 2) / m.KL(0.0)).tolist())
    chk = {}
    for n in ('axis_L64_Lt12.json', 'axis_L128_Lt14.json'):
        B = rec(n); qb = np.array(B['q']); Kb = np.array(B['K'])
        common = [0.2, 0.4, 0.8, 1.6, np.pi]
        chk[n] = {str(round(c, 4)): dict(T=float(np.interp(c, qb[:len(qb) // 2 + 1], Kb[1][:len(qb) // 2 + 1] / Kb[1][0])),
                                         ref=float(np.interp(c, q, rT))) for c in common}
        chk[n]['K0_T'] = float(Kb[1][0])
    out['grid_checks'] = chk
    dg = {}
    for n in ('diag_L16_Lt0.json', 'diag_L24_Lt0.json'):
        p = OUT / 'records' / n
        if p.exists():
            D = rec(n); Kd = np.array(D['K']); dg[n] = dict(q=D['q'], ratio_L=(Kd[0] / Kd[0][0]).tolist(), ratio_T=(Kd[1] / Kd[1][0]).tolist(),
                                                           K0=float(Kd[1][0]))
    out['diagonal_reported'] = dg
    return out


if __name__ == '__main__':
    OUT.mkdir(parents=True, exist_ok=True)
    if sys.argv[1] == 'g4':
        r = g4(); print(json.dumps(r, indent=1)); (OUT / 'gate4.json').write_text(json.dumps(r, indent=1) + '\n')
    else:
        r = score(); print(json.dumps({k: v for k, v in r.items() if k != 'axis_curve'}, indent=1))
        (OUT / 'scores.json').write_text(json.dumps(r, indent=1) + '\n')

"""EX-GC164 scorer: reads results/EX-GC164/exgc164_main.json, scores F1-F4b and G2 (plan spec/EX-GC164_plan.md)."""
import json
from pathlib import Path
import numpy as np
from scipy.special import kv
ROOT = Path(__file__).resolve().parents[1]
R = json.loads((ROOT / 'results/EX-GC164/exgc164_main.json').read_text())
th = np.array(R['theta'])
SETS = {'A': (0.4, 0.5, 0.6), 'A/2': (0.2, 0.25, 0.3)}


def get(kind, mode, s, t, n):
    for r in R['runs']:
        if (r['kind'], r['mode'], r['set'], r['t'], r['n']) == (kind, mode, s, t, n):
            return np.array(r['V'])
    raise KeyError


def Rc(L, s):
    c = R['weights'][s][1:]
    num = sum(sum(ci * (M * L * m) ** 2 * kv(2, M * L * m) / 2 for ci, M in zip(c, SETS[s])) / m ** 5 for m in range(1, 400, 2))
    den = sum(1 / m ** 5 for m in range(1, 400, 2))
    return (den + num) / den   # light field contributes 1 per harmonic


def argmins(V):
    """interior/endpoint local minima on [0, pi] (V even about 0 and pi)."""
    Vx = np.concatenate([V[1:2], V, V[-2:-1]])
    return [i for i in range(len(V)) if Vx[i + 1] < Vx[i] and Vx[i + 1] < Vx[i + 2]]


res, rows = {}, []
i_pi, i_half = len(th) - 1, (len(th) - 1) // 2
F1 = F2 = F3 = F4 = True
F4b, F4b_n = True, 0
for t in (0.5, 1.0):
    for n in (2, 3, 4, 6, 8, 12, 16, 24, 32):
        L = n / t
        lw = get('W', 'light', None, t, n); F1 &= argmins(lw) == [i_pi]
        nv = get('naive', 'light', None, t, n)
        F2 &= argmins(nv) == ([i_pi] if n % 2 == 0 else [i_half])
        hv = get('hop', 'light', None, t, n); F3 &= np.max(np.abs(hv - hv[0])) <= 1e-12 * abs(hv[0])
        dl = lw[i_pi] - lw[0]
        for s in SETS:
            pv = get('W', 'paired', s, t, n)
            ok = argmins(pv) == [i_pi] and pv[i_pi] < pv[0]
            F4 &= ok
            ratio = (pv[i_pi] - pv[0]) / dl
            rc = Rc(L, s)
            if L >= 4:
                F4b_n += 1; F4b &= 0.5 <= ratio / rc <= 2
            pl, mi = get('W', 'plus', s, t, n), get('W', 'minus', s, t, n)
            rows.append(dict(t=t, n=n, L=L, set=s, light_dpi=dl, paired_dpi=pv[i_pi] - pv[0], ratio=ratio, Rc=rc,
                             paired_min=[float(th[i]) for i in argmins(pv)],
                             plus_min=[float(th[i]) for i in argmins(pl)], minus_min=[float(th[i]) for i in argmins(mi)],
                             plus_dpi=pl[i_pi] - pl[0], minus_dpi=mi[i_pi] - mi[0],
                             mass=2 * t * np.sin(np.pi / (2 * n)),
                             curv_pi=float((2 * pv[i_pi - 1] - 2 * pv[i_pi]) / (th[1] - th[0]) ** 2)))
g2 = R['G2']; G2 = abs(g2['48'] / g2['64'] - 1) <= 1e-3
score = dict(F1=bool(F1), F2=bool(F2), F3=bool(F3), F4=bool(F4), F4b=bool(F4b), F4b_points=F4b_n, G2=bool(G2), G2_values=g2)
(ROOT / 'results/EX-GC164/exgc164_score.json').write_text(json.dumps(dict(score=score, rows=rows), indent=1, default=float))
print(json.dumps(score, indent=1))
print('t  n   L    set  light_dpi    paired_dpi   ratio    Rc      ratio/Rc  minus_min plus_min')
for r in rows:
    print(f"{r['t']:.1f} {r['n']:2d} {r['L']:5.1f} {r['set']:4s} {r['light_dpi']:.3e} {r['paired_dpi']:.3e} {r['ratio']:.3e} {r['Rc']:.3e} {r['ratio']/r['Rc']:.3f} {r['minus_min']} {r['plus_min']}")

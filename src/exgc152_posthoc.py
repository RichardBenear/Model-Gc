"""EX-GC152 post-hoc readings (after scoring; not registered).  (1) Per-mass gap P - H085 fitted by a polynomial in m:
the substrate gap of any regulator combination is b1 x STr m (an odd-in-m lattice term).  (2) Five-mass combinations
with STr m^k = 0 for k = 0..3 (odd moments cancelled too): P vs H085 and the continuum EH scale for each.
CVM, our construction."""
import json, glob, itertools
from pathlib import Path
import numpy as np
ROOT = Path(__file__).resolve().parents[1]; OUT = ROOT / 'results/EX-GC152'
M = np.array([0.075, 0.15, 0.225, 0.3, 0.45, 0.6, 0.9, 1.2, 1.8, 2.4]); SIG = (('cos2', 1), ('sin2', 1), ('cos1', -1), ('sin1', -1))
BASE = np.array([.3, .6, .9, 1.2]); CB = np.array([1, -2, 9 / 7, -2 / 7]); REF = (CB * BASE ** 2 * np.log(BASE ** 2)).sum()


def main():
    T = {t: np.array([sum(sg * np.array(json.loads(Path(f).read_text())['out']['ch'][c]['flav']) for c, sg in SIG)
                      for f in sorted(glob.glob(str(OUT / f'records/D_L8_{t}_s*_p1.json')))]) for t in ('P', 'H085')}
    g = T['P'].mean(0) - T['H085'].mean(0); res = dict(per_mass_gap=g.tolist())
    res['gap_poly3'] = np.polyfit(M, g, 3)[::-1].tolist(); res['STr_m_base'] = float((CB * BASE).sum())
    res['predicted_base_gap_per_s'] = res['gap_poly3'][1] * res['STr_m_base']
    combos = []
    for idx in itertools.combinations(range(10), 5):
        ms = M[list(idx)]; A = np.array([ms ** k for k in range(4)]); w = np.r_[1, np.linalg.solve(A[:, 1:], -A[:, 0])]
        p, h = T['P'][:, list(idx)] @ w, T['H085'][:, list(idx)] @ w
        combos.append(dict(m=ms.tolist(), w=w.tolist(), D_EH=float(-1.198 * (w * ms ** 2 * np.log(ms ** 2)).sum() / REF),
                           P=[float(p.mean()), float(p.std(ddof=1) / np.sqrt(len(p)))], H085=[float(h.mean()), float(h.std(ddof=1) / np.sqrt(len(h)))]))
    z = np.array([(c['P'][0] - c['H085'][0]) / np.hypot(c['P'][1], c['H085'][1]) for c in combos])
    res['odd_cancelled'] = dict(n=len(combos), gap_z_mean=float(z.mean()), gap_z_max_abs=float(np.abs(z).max()),
                                n_DEH_positive=int(sum(c['D_EH'] > 0 for c in combos)),
                                n_P_negative=int(sum(c['P'][0] < 0 for c in combos)),
                                ladder={str(u): next(c for c in combos if np.allclose(c['m'], [u * k for k in (1, 2, 3, 4, 6)])) for u in (0.075, 0.15, 0.3)})
    (OUT / 'posthoc.json').write_text(json.dumps(res, indent=1) + '\n')
    print(json.dumps({k: v for k, v in res.items() if k != 'per_mass_gap'} | {'odd_cancelled': {k: v for k, v in res['odd_cancelled'].items()}}, indent=1)[:2500])


if __name__ == '__main__': main()

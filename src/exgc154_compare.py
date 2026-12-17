"""EX-GC154: continuum forecast (results/EX-GC154/cont_*.json) vs the lattice even part (EX-GC153 scores) and the
long-wave Einstein estimate D_EH(s) = -1.198 s^2.  CVM, our construction."""
import json
from pathlib import Path
ROOT = Path(__file__).resolve().parents[1]; O = ROOT / 'results/EX-GC154'
W = [1, -2, 9 / 7, -2 / 7]; BASE = [0.3, 0.6, 0.9, 1.2]


def D(f, s):
    pm = json.loads((O / f).read_text())['per_mass']; return sum(w * pm[str(round(m * s, 6))]['D'] for w, m in zip(W, BASE))


def main():
    L153 = json.loads((ROOT / 'results/EX-GC153/scores.json').read_text()); res = {}
    for s in (0.25, 0.5, 1.0, 2.0):
        c = [D(f, s) for f in ('cont_Lam6.0_z6.0_d0.04.json', 'cont_Lam8.0_z8.0_d0.04.json')]
        r = dict(cont_Lam6=c[0], cont_Lam8=c[1], D_EH=-1.198 * s * s, cont_over_EH=c[1] / (-1.198 * s * s))
        if str(s) in L153['P']:
            r['lattice_even_P'] = L153['P'][str(s)]['even']; r['lattice_even_H085'] = L153['H085'][str(s)]['even']
            r['lattice_over_cont'] = L153['P'][str(s)]['even'][0] / c[1]
        res[str(s)] = r
    c4 = D('cont_Lam12.0_z6.0_d0.04.json', 4.0); res['4.0'] = dict(cont_Lam12=c4, D_EH=-1.198 * 16, cont_over_EH=c4 / (-1.198 * 16))
    (O / 'summary.json').write_text(json.dumps(res, indent=1) + '\n'); print(json.dumps(res, indent=1))


if __name__ == '__main__': main()

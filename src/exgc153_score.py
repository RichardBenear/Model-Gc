"""EX-GC153 scorer (frozen with spec/EX-GC153_plan.md): even part D_even(s) = (D(+s m) + D(-s m)) / 2 of the usual
regulator combination, +m from EX-GC152 records, -m from EX-GC153 records.  CVM, our construction."""
import json, glob, sys
from pathlib import Path
import numpy as np
ROOT = Path(__file__).resolve().parents[1]; sys.path.insert(0, str(ROOT / 'src'))
import exgc153_run as X
OUT = ROOT / 'results/EX-GC153'; O152 = ROOT / 'results/EX-GC152'
SIG = (('cos2', 1), ('sin2', 1), ('cos1', -1), ('sin1', -1)); D_EH1 = -1.198; GAP152 = 1.1056


def ms(x): x = np.asarray(x, float); return float(x.mean()), float(x.std(ddof=1) / np.sqrt(len(x)))


def pv(flav, masses, s, sign):
    return sum(c * flav[masses.index(round(sign * m * s, 6))] for m, c in X.BASE)


def main():
    res = dict(n={}, scales=list(X.SCALES)); E_ = {}; chk = []
    for t in ('P', 'H085'):
        rows = []
        for f in sorted(glob.glob(str(OUT / f'records/D_L8_{t}_s*_p1.json'))):
            o = json.loads(Path(f).read_text())['out']; q = json.loads((O152 / 'records' / Path(f).name).read_text())['out']
            for c, _ in SIG: chk.append(abs(o['ch'][c]['flav'][X.MASSES.index(0.3)] - q['ch'][c]['flav'][X.POS152.index(0.3)]))
            row = []
            for s in X.SCALES:
                dp = sum(sg * pv(q['ch'][c]['flav'], X.POS152, s, 1) for c, sg in SIG)
                dn = sum(sg * pv(o['ch'][c]['flav'], X.MASSES, s, -1) for c, sg in SIG)
                row.append([dp, dn, (dp + dn) / 2])
            rows.append(row)
        E_[t] = np.array(rows); res['n'][t] = len(rows)                     # (samples, scales, [plus, minus, even])
        res[t] = {str(s): dict(plus=ms(E_[t][:, i, 0]), minus=ms(E_[t][:, i, 1]), even=ms(E_[t][:, i, 2]),
                               even_over_EH=float(E_[t][:, i, 2].mean() / (D_EH1 * s * s))) for i, s in enumerate(X.SCALES)}
    res['C0_plus03_reproduces_EX-GC152'] = dict(max_abs_diff=float(max(chk)), pass_=bool(max(chk) < 1e-9))
    i1 = X.SCALES.index(1.0); eP, eH = E_['P'][:, i1, 2], E_['H085'][:, i1, 2]
    gap = float(eP.mean() - eH.mean()); gse = float(np.hypot(eP.std(ddof=1) / np.sqrt(len(eP)), eH.std(ddof=1) / np.sqrt(len(eH))))
    res['even_gap_s1'] = [gap, gse]
    res['E1_pairing_removes_substrate_dependence'] = 'PASS' if abs(gap) < 3 * gse and abs(gap) < 0.2 * GAP152 else 'FAIL'
    res['E2_EH_sign_both'] = 'PASS' if all(m <= -3 * s for m, s in (ms(eP), ms(eH))) else 'FAIL'
    pooled = np.r_[eP, eH]; ratio = float(pooled.mean() / D_EH1); res['pooled_even_s1'] = ms(pooled); res['ratio_to_EH'] = ratio
    res['E3_EH_size'] = 'PASS' if 0.5 <= ratio <= 2.0 else 'FAIL'
    e = [res[k] for k in ('E1_pairing_removes_substrate_dependence', 'E2_EH_sign_both', 'E3_EH_size')]
    res['decision'] = ('Einstein sign and size on random points once the lattice odd term is removed: propose box 12 (Poisson, paired)'
                       if e == ['PASS'] * 3 else 'sign right, size off: report' if e[:2] == ['PASS', 'PASS'] else
                       'pairing does not remove the substrate dependence: the odd-term account is incomplete' if e[0] == 'FAIL' else
                       'substrate dependence removed but the Einstein sign is not there: report')
    res['cpu_h'] = float(sum(json.loads(l)['cpu_s'] for l in (OUT / 'ledger.jsonl').read_text().splitlines() if l.strip()) / 3600)
    (OUT / 'scores.json').write_text(json.dumps(res, indent=1) + '\n'); print(json.dumps(res, indent=1))


if __name__ == '__main__': main()

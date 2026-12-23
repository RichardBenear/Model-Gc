"""EX-GC174Y scorer.  D = 2[Pi(2) - Pi(1)] = 4 [ln det(build 2) - ln det(build 1)] / eps^2 (translate trick).
Signed S = ln|det D| - 2 ln det P; ring: fermion modes summed with weights, bosons k = 0 from EX-GC174X records.
No-ring tensor references: EX-GC158 (fermion) and EX-GC174X (boson) records.  CVM, our construction."""
import json, sys
from pathlib import Path
ROOT = Path(__file__).resolve().parents[1]; sys.path.insert(0, str(ROOT / 'src'))
import exgc174y_run as Y, exgc174x_score as XS
EPS = 0.01; RY = ROOT / 'results/EX-GC174Y/records'


def ytot(box, part, ch):
    nch = Y.BOX[box][3]; s = {}
    for k in range(nch):
        p = RY / f'{box}_{part}_{ch}_c{k}.json'
        if not p.exists(): return None
        for m, d in json.loads(p.read_text())['logdet'].items():
            for q, v in d.items(): s.setdefault(m, {}).setdefault(q, 0.0); s[m][q] += v
    return s


def xtot(box, ch, kind=None):
    d = XS.tot(XS.R8 if kind is None else XS.RX, box, ch, kind); a = Y.BOX[box][2]
    return {str(round(float(m) / a, 6)): v for m, v in d.items()}


def Dd(v2, v1): return 4 * (v2 - v1) / EPS ** 2


def main():
    out = {}
    for box in ('C32', 'F64'):
        o = {}; F = {c: xtot(box, c) for c in ('cos1', 'cos2')}; B0 = {c: xtot(box, c, 'B0') for c in ('cos1', 'cos2')}
        def even(f): return {mp: (f(str(mp)) + f(str(-mp))) / 2 for mp in Y.PHYS}
        tF = even(lambda m: Dd(F['cos2'][m], F['cos1'][m])); tB = even(lambda m: -2 * Dd(B0['cos2'][m], B0['cos1'][m]))
        o['tensor_noring'] = {str(mp): dict(F=tF[mp], B=tB[mp], S=tF[mp] + tB[mp]) for mp in Y.PHYS}
        rg = {c: ytot(box, 'ring', c) for c in ('cos1', 'cos2')}
        if all(rg.values()):
            def ringS(c, m):
                v = rg[c][m]; f = sum(w * v[f'F{k:.4f}'] for k, w in Y.KF); b = B0[c][m] + sum(w * v[f'B{k:.4f}'] for k, w in Y.KB)
                return f, -2 * b
            o['ring'] = {}
            for mp in Y.PHYS:
                vals = []
                for m in (str(mp), str(-mp)):
                    f2, b2 = ringS('cos2', m); f1, b1 = ringS('cos1', m); vals.append((Dd(f2, f1), Dd(b2, b1)))
                Fe = (vals[0][0] + vals[1][0]) / 2; Be = (vals[0][1] + vals[1][1]) / 2
                o['ring'][str(mp)] = dict(F=Fe, B=Be, S=Fe + Be, S_plus=sum(vals[0]), S_minus=sum(vals[1]))
        cf = {c: ytot(box, 'conf', c) for c in ('conf1_1', 'conf1_2')}
        if all(cf.values()):
            o['conf'] = {}
            for mp in Y.PHYS:
                e = [(Dd(cf['conf1_2'][m]['F'], cf['conf1_1'][m]['F']), -2 * Dd(cf['conf1_2'][m]['B0'], cf['conf1_1'][m]['B0'])) for m in (str(mp), str(-mp))]
                Fe = (e[0][0] + e[1][0]) / 2; Be = (e[0][1] + e[1][1]) / 2; S = Fe + Be
                o['conf'][str(mp)] = dict(F=Fe, B=Be, S=S, ratio_conf_tt=S / o['tensor_noring'][str(mp)]['S'],
                                          F_ratio=Fe / tF[mp], B_ratio=Be / tB[mp])
        for part in ('wils05', 'wils15'):
            wl = {c: ytot(box, part, c) for c in ('cos1', 'cos2')}
            if not all(wl.values()): continue
            o[part] = {}
            for mp in Y.PHYS:
                e = [(Dd(wl['cos2'][m]['F'], wl['cos1'][m]['F']), -2 * Dd(wl['cos2'][m]['B0'], wl['cos1'][m]['B0'])) for m in (str(mp), str(-mp))]
                Fe = (e[0][0] + e[1][0]) / 2; Be = (e[0][1] + e[1][1]) / 2
                o[part][str(mp)] = dict(F=Fe, B=Be, S=Fe + Be, B_over_F=abs(Be / Fe), S_plus=sum(e[0]), S_minus=sum(e[1]))
        out[box] = o
    sc = {}; M = [str(m) for m in Y.PHYS]
    g = lambda b, p: out.get(b, {}).get(p)
    if g('C32', 'ring') and g('F64', 'ring'):
        sc['R1_ring_einstein'] = all(out[b]['ring'][m]['S'] < 0 for b in ('C32', 'F64') for m in M)
        r2 = [abs(out['F64']['ring'][m]['S'] / out['F64']['tensor_noring'][m]['S']) for m in M]; sc['R2_ring_size'] = dict(values=r2, passed=all(1 <= x <= 4 for x in r2))
        r3 = [abs(out['F64']['ring'][m]['S'] / out['C32']['ring'][m]['S']) for m in M]; sc['R3_ring_scaling'] = dict(values=r3, passed=all(2.5 <= x <= 6 for x in r3))
    if g('F64', 'conf'):
        n1 = [out['F64']['conf'][m]['ratio_conf_tt'] for m in M]; sc['N1_one_G'] = dict(values=n1, target=-12, passed=all(-15 <= x <= -9 for x in n1))
    if g('C32', 'conf') and g('F64', 'conf'):
        sc['N2_conf_sign'] = all(out[b]['conf'][m]['S'] > 0 for b in ('C32', 'F64') for m in M)
    if all(g(b, p) for b in ('C32', 'F64') for p in ('wils05', 'wils15')):
        sc['W1_wilson_sign'] = all(out[b][p][m]['S'] < 0 for b in ('C32', 'F64') for p in ('wils05', 'wils15') for m in M)
        w2 = [out['F64'][p][m]['B_over_F'] for p in ('wils05', 'wils15') for m in M]; sc['W2_imbalance'] = dict(values=w2, passed=all(1.2 <= x <= 2.0 for x in w2))
    res = dict(tables=out, scores=sc); (ROOT / 'results/EX-GC174Y/scores.json').write_text(json.dumps(res, indent=1) + '\n')
    print(json.dumps(sc, indent=1)); print(json.dumps(out, indent=1))


if __name__ == '__main__': main()

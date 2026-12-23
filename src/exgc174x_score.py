"""EX-GC174X scorer: fermion from EX-GC158 records, bosons from EX-GC174X records (same builds, blocks, masses).
Pi(n) = 2 [ln det(cos n, +eps) - ln det(flat)] / eps^2 (EX-GC158 translate trick), D = 2 [Pi(2) - Pi(1)].
Signed S = ln|det D| - 2 ln det P.  Paired even part Dbar = [D(+m) + D(-m)] / 2.   CVM, our construction.
    python src/exgc174x_score.py"""
import json, sys
from pathlib import Path
ROOT = Path(__file__).resolve().parents[1]; sys.path.insert(0, str(ROOT / 'src'))
import exgc158_run as G8
EPS = 0.01; R8 = ROOT / 'results/EX-GC158/records'; RX = ROOT / 'results/EX-GC174X/records'
W = [1, -2, 9 / 7, -2 / 7]; PHYS = [0.3, 0.6, 0.9, 1.2]


def tot(dirp, name, ch, kind=None):
    L, Lt, ms, nch = G8.CONF[name]; s = {}
    for k in range(nch):
        p = dirp / f'{name}_{ch}_c{k}.json'
        if not p.exists(): return None
        r = json.loads(p.read_text()); v = r['logdet'] if kind is None else r['logdet'][kind]
        for m, x in v.items(): s[m] = s.get(m, 0.0) + x
    return s


def Dof(name, kind=None):
    d = R8 if kind is None else RX; f = {ch: tot(d, name, ch, kind) for ch in ('flat', 'cos1', 'cos2')}
    if any(v is None for v in f.values()): return None
    return {m: 2 * (2 * (f['cos2'][m] - f['flat'][m]) - 2 * (f['cos1'][m] - f['flat'][m])) / EPS ** 2 for m in f['flat']}


def table(name, kind):
    F = Dof(name); Bb = Dof(name, kind)
    if F is None or Bb is None: return None
    L, Lt, ms, nch = G8.CONF[name]; rows = {}
    for mp, m in zip(PHYS, ms):
        kp, km = str(round(m, 6)), str(round(-m, 6))
        Sp, Sm = F[kp] - 2 * Bb[kp], F[km] - 2 * Bb[km]
        rows[str(mp)] = dict(F_even=(F[kp] + F[km]) / 2, F_odd=(F[kp] - F[km]) / 2, B_even=-(Bb[kp] + Bb[km]),
                             S_even=(Sp + Sm) / 2, S_odd=(Sp - Sm) / 2, ratio=(Sp + Sm) / (F[kp] + F[km]))
    pv = {q: sum(w * rows[str(m)][q] for w, m in zip(W, PHYS)) for q in ('F_even', 'B_even', 'S_even')}
    return dict(rows=rows, pv=pv)


if __name__ == '__main__':
    out = {}
    for name in ('C32', 'F64', 'F128', 'F256'):
        out[name] = {kd: table(name, kd) for kd in (['B0', 'BS'] if name in ('C32', 'F64') else ['B0'])}
    cont = json.loads((ROOT / 'results/EX-GC174X/cont.json').read_text())
    sc = {}; ok = lambda n: out[n]['B0'] is not None
    S1 = [out[n]['B0']['rows'][str(m)]['S_even'] < 0 for n in ('F64', 'F128', 'F256') if ok(n) for m in PHYS]
    sc['S1_einstein_sign_all'] = dict(n=len(S1), passed=all(S1) and len(S1) == 12)
    S2 = [1.5 <= out[n]['B0']['rows'][str(m)]['ratio'] <= 6 for n in ('F64', 'F128') if ok(n) for m in PHYS]
    sc['S2_ratio_1.5_6'] = dict(n=len(S2), passed=all(S2) and len(S2) == 8)
    if ok('F64') and ok('C32'):
        r = [abs(out['F64']['B0']['rows'][str(m)]['S_even'] / out['C32']['B0']['rows'][str(m)]['S_even']) for m in PHYS]
        sc['S3_cutoff_scaling'] = dict(values=r, passed=all(2.5 <= x <= 6 for x in r))
    if ok('F256'):
        c = cont['L32.0_Lt2.0_Lam6.0_z4.0']; cb = sum(-2 * w * c[str(m)]['B0'] for w, m in zip(W, PHYS))
        cs = sum(-2 * w * c[str(m)]['BS'] for w, m in zip(W, PHYS)); lb = out['F256']['B0']['pv']['B_even']
        sc['S4_boson_vs_continuum'] = dict(lattice=lb, cont_xi0=cb, cont_BS=cs, rel=abs(lb - cb) / abs(cb),
                                           passed=abs(lb - cb) <= 0.15 * abs(cb) and abs(lb - cb) < abs(lb - cs))
    if out['F64']['BS'] is not None and ok('F64'):
        r = [abs(out['F64']['BS']['rows'][str(m)]['S_even']) / abs(out['F64']['B0']['rows'][str(m)]['S_even']) for m in PHYS]
        sc['S5_BS_cancels'] = dict(values=r, passed=all(x < 0.3 for x in r))
    res = dict(tables=out, scores=sc); (ROOT / 'results/EX-GC174X/scores.json').write_text(json.dumps(res, indent=1) + '\n')
    print(json.dumps(sc, indent=1))
    for n in out:
        for kd, t in out[n].items():
            if t: print(n, kd, {m: {q: round(v, 4) for q, v in r.items()} for m, r in t['rows'].items()}, 'PV', {q: round(v, 6) for q, v in t['pv'].items()})

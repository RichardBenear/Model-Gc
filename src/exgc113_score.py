"""EX-GC113 scorer (frozen predictions in spec/EX-GC113_plan.md) -> results/EX-GC113/EX-GC113_results.json.
Spectrum A's uniform, temporal and lapse responses at mu = 0.1, L = 20 come from GC112's records.
Our construction; not LaViolette's Model G and not Chain Theory."""
import json, sys
from pathlib import Path
import numpy as np
sys.path.insert(0, str(Path(__file__).resolve().parent))
from exgc104 import tt_basis, DIRS
from exgc113 import SPEC, GAUGE, VECTOR, gauge_tensor
ROOT = Path(__file__).resolve().parents[1]; OUT = ROOT / 'results/EX-GC113'
INVK = ('xx', 'xxyy', 'xy'); KTT_CONT = dict(A=0.0077693, C=0.0010958)       # per mu^2 (Codex GC108 formula)
k6 = lambda m: round(m, 6)


def from_inv(Q, e, f):
    """exgc104.from_inv over all four indices. (exgc104's version keeps only the 3x3 spatial block; S1(d) caught this.)"""
    a = Q['xx']; b = (Q['xxyy'] - 2 * a) / 2; c = Q['xy'] / 2; e = np.asarray(e); f = np.asarray(f)
    de, df = np.diag(e), np.diag(f); off = ~np.eye(4, dtype=bool)
    return a * (de * df).sum() + b * (np.outer(de, df)[off]).sum() + c * (e * f)[off].sum()


BA = tt_basis(DIRS['100'], 4)
REC = [json.loads(p.read_text()) for p in (OUT / 'records').glob('*.json')]
G112 = [json.loads(p.read_text()) for p in (ROOT / 'results/EX-GC112/records').glob('*.json')]


def piece(m, L, what, q=None):
    """Raw per-flavour data: 'uni' -> inv dict; 'tim' -> inv dict at q; 'lapse' -> (uni, x at q); ('gauge', g) at q."""
    for r in REC:
        if k6(r['m']) != k6(m) or r['L'] != L: continue
        if what == 'uni' and 'uni' in r: return {k: r['uni'][k]['Pi'] for k in INVK}
        if q is not None and abs(r['q'] - q) > 1e-12: continue
        if what == 'tim' and 'tim' in r: return {k: r['tim'][k]['Pi'] for k in INVK}
        if what == 'lapse' and 'lapse' in r: return (r['lapse']['uni']['Pi'], r['lapse']['x']['Pi'])
        if isinstance(what, tuple) and 'gauge' in r and what[1] in r['gauge']: return r['gauge'][what[1]]['Pi']
    for r in G112:                                                                           # spectrum A at mu = 0.1
        if k6(r['m']) != k6(m) or r['L'] != L: continue
        if what == 'uni' and r['kind'] == 'uni': return {k: r['inv'][k]['Pi'] for k in INVK}
        if what == 'tim' and r['kind'] == 'tim' and abs(r['q'] - q) < 1e-12: return {k: r['inv'][k]['Pi'] for k in INVK}
        if what == 'lapse' and r['kind'] == 'lapse' and abs(r['q'] - q) < 1e-12:
            u = next(s for s in G112 if k6(s['m']) == k6(m) and s['L'] == L and s['kind'] == 'uni'); return (u['lapse']['Pi'], r['lapse']['Pi'])
    return None


def analyse(spec, mu, L, q=0.01):
    fl = [(f * mu, w) for f, w in SPEC[spec]]; S = lambda g: sum(w * g(m) for m, w in fl)
    U = {k: S(lambda m: piece(m, L, 'uni')[k]) for k in INVK}; out = dict(U=U)
    KTT = KTT_CONT[spec] * mu ** 2; out['K_TT_cont'] = KTT
    try:
        Qt = {k: S(lambda m: piece(m, L, 'tim', q)[k] - piece(m, L, 'uni')[k]) / q ** 2 for k in INVK}
        out['Kp'] = from_inv(Qt, BA['p'], BA['p']); out['Kx'] = from_inv(Qt, BA['x'], BA['x'])
    except TypeError: pass
    try:
        out['KN'] = S(lambda m: piece(m, L, 'lapse', q)[1] - piece(m, L, 'lapse', q)[0]) / q ** 2; out['oneG'] = 2 * out['Kp'] / out['KN']
    except (TypeError, KeyError): pass
    out['gauge'] = {}
    for g in GAUGE:
        e = gauge_tensor(*GAUGE[g], q); P0 = from_inv(U, e, e); d = dict(Pi0=P0, r0=P0 / (KTT * mu ** 2))
        try:
            Pq = S(lambda m: piece(m, L, ('gauge', g), q)); d.update(Piq=Pq, secant=(Pq - P0) / q ** 2)
            if 'Kp' in out: d['r2'] = d['secant'] / (0.5 * (out['Kp'] + out['Kx']))
        except TypeError: pass
        out['gauge'][g] = d
    return out


R = dict(C01=analyse('C', 0.1, 20), A01=analyse('A', 0.1, 20), C02=analyse('C', 0.2, 16),
         C005_L24=analyse('C', 0.05, 24), C005_L28=analyse('C', 0.05, 28))
try: R['C01_L24'] = analyse('C', 0.1, 24)
except TypeError: R['C01_L24'] = None
try: R['C01_q002'] = analyse('C', 0.1, 20, 0.02)
except TypeError: R['C01_q002'] = None
# S1
imag = max(max(v['imag'] for blk in ('uni', 'tim', 'gauge', 'uni_direct') if blk in r for v in r[blk].values()) for r in REC)
rep = 0.0
for r in REC:
    if r['kind'] != 'repro': continue
    for s in G112:
        if k6(s['m']) == k6(r['m']) and s['L'] == 20 and s['kind'] == 'uni': rep = max(rep, *(abs(r['uni'][k]['Pi'] / s['inv'][k]['Pi'] - 1) for k in INVK))
        if k6(s['m']) == k6(r['m']) and s['L'] == 20 and s['kind'] == 'tim' and abs(s['q'] - 0.01) < 1e-12: rep = max(rep, *(abs(r['tim'][k]['Pi'] / s['inv'][k]['Pi'] - 1) for k in INVK))


def FP(e, k):
    k = np.asarray(k, float); tr = np.trace(e); ke = e @ k
    return 0.25 * (k @ k) * np.sum(e * e) - 0.5 * ke @ ke + 0.5 * (k @ e @ k) * tr - 0.25 * (k @ k) * tr ** 2


fp = dict(gauge={g: FP(gauge_tensor(*GAUGE[g], 0.01), 0.01 * np.asarray(GAUGE[g][0], float)) / 1e-4 for g in GAUGE},
          TT=[FP(BA[t], [0, 0, 0, 0.01]) / 1e-4 for t in ('p', 'x')])
dd = 0.0
for r in REC:
    if 'uni_direct' in r:
        for g, v in r['uni_direct'].items():
            e = gauge_tensor(*GAUGE[g], r['q']); dd = max(dd, abs(from_inv({k: r['uni'][k]['Pi'] for k in INVK}, e, e) / v['Pi'] - 1))
S1 = dict(a=rep, b=imag, c=fp, d=dd)
c20, c24 = R['C01'], R['C01_L24']
if c24 and 'Kp' in c24:
    S1['e'] = dict(U=abs(c24['gauge']['ax_v']['Pi0'] / c20['gauge']['ax_v']['Pi0'] - 1), Kp=abs(c24['Kp'] / c20['Kp'] - 1),
                   secant_abs=abs(c24['gauge']['ax_v']['secant'] - c20['gauge']['ax_v']['secant']) / c20['Kp'])
    e_ok = S1['e']['U'] <= 0.01 and S1['e']['Kp'] <= 0.01 and S1['e']['secant_abs'] <= 0.002
else: e_ok = False; S1['e'] = 'missing'
S1['pass'] = bool(rep <= 1e-12 and imag <= 1e-12 and all(abs(fp['gauge'][g]) < 1e-12 for g in VECTOR) and all(abs(v - 0.25) < 1e-12 for v in fp['TT']) and dd <= 1e-10 and e_ok)
r2 = {f'{nm}_{g}': R[nm]['gauge'][g].get('r2') for nm in ('C01', 'A01', 'C02') for g in VECTOR}
P1 = dict(r2=r2); P1['pass'] = bool(all(v is not None and abs(v) <= 0.01 for v in r2.values()))
r0 = dict(A01=R['A01']['gauge']['ax_v']['r0'], C02=R['C02']['gauge']['ax_v']['r0'], C01=R['C01']['gauge']['ax_v']['r0'], C005=R['C005_L28']['gauge']['ax_v']['r0'])
P2 = dict(r0=r0, r0_all_vector={nm: {g: R[nm]['gauge'][g]['r0'] for g in VECTOR} for nm in ('A01', 'C02', 'C01', 'C005_L28')})
P2['pass'] = bool(abs(r0['C01']) <= 0.1 * abs(r0['A01']) and abs(r0['C02']) > abs(r0['C01']) > abs(r0['C005']) and abs(r0['C005']) <= 0.5 and abs(r0['A01']) >= 10)
c = R['C01']; KT = c['K_TT_cont']
P3 = dict(Kp=c['Kp'], Kx=c['Kx'], KN=c['KN'], oneG=c['oneG'], Kp_vs_cont=c['Kp'] / KT - 1, Kx_vs_cont=c['Kx'] / KT - 1)
P3['pass'] = bool(min(c['Kp'], c['Kx'], c['KN']) > 0 and abs(P3['Kp_vs_cont']) <= 0.1 and abs(P3['Kx_vs_cont']) <= 0.1 and 0.235 <= c['oneG'] <= 0.265)
out = dict(S1=S1, P1=P1, P2=P2, P3=P3, runs=R, cpu_h=sum(r['cpu_s'] for r in REC) / 3600, n_records=len(REC))
(OUT / 'EX-GC113_results.json').write_text(json.dumps(out, indent=1, default=float) + '\n')
for k in ('S1', 'P1', 'P2', 'P3'): print(k, 'pass' if out[k]['pass'] else 'FAIL', json.dumps({a: b for a, b in out[k].items() if a != 'pass'}, default=float))
for nm, v in R.items():
    if v: print(nm, {k: (round(v[k], 8) if isinstance(v.get(k), float) else None) for k in ('Kp', 'Kx', 'KN', 'oneG')}, {g: {a: '%.3g' % b for a, b in d.items()} for g, d in v['gauge'].items()})
print('cpu_h', out['cpu_h'])

"""EX-GC108 scoring (plan S1, P1-P5) -> results/EX-GC108/EX-GC108_results.json.
Combination over flavours (weights from exgc108.FLAV); temporal coefficients via GC104's invariant shortcut.
Our construction; not LaViolette's Model G and not Chain Theory."""
import json, sys
from pathlib import Path
import numpy as np
sys.path.insert(0, str(Path(__file__).resolve().parent))
from exgc104 import tt_basis, from_inv, DIRS
from exgc108 import MUS, FLAV, Q, ALPHA, SPATIAL, SMOOTH_SP
ROOT = Path(__file__).resolve().parents[1]; OUT = ROOT / 'results/EX-GC108'; REC = OUT / 'records'
R = {(round(r['m'], 6), r['L']): r for r in (json.loads(p.read_text()) for p in REC.glob('*.json'))}
CH = json.loads((OUT / 'checks.json').read_text())


def comb(mu, L, getter):
    return sum(w * getter(R[(round(f * mu, 6), L)]) for f, w in FLAV)


def coeffs(mu, L, smooth=False):
    if not all((round(f * mu, 6), L) in R for f, _ in FLAV): return None
    part = 'Pi'; tk = 's_tim' if smooth else 'tim'; sk = 's_spa' if smooth else 'spa'
    Qt = {k: comb(mu, L, lambda r: (r[tk][k][part] - r['uni'][k][part]) / Q ** 2) for k in ('xx', 'xxyy', 'xy')}
    U = {k: comb(mu, L, lambda r: r['uni'][k][part]) for k in ('xx', 'xxyy', 'xy')}
    out = dict(uniform_inv=U)
    def Kt(dn, t):
        B = tt_basis(DIRS[dn], 4); return from_inv(Qt, B[t], B[t])
    def Ut(dn, t):
        B = tt_basis(DIRS[dn], 4); return from_inv(U, B[t], B[t])
    chans = SMOOTH_SP if smooth else SPATIAL
    for dn, t in chans:
        kt = Kt(dn, t)                    # spatial: subtract the channel's own uniform (from invariants, per flavour)
        ks = comb(mu, L, lambda r: (r[sk][f'{dn}_{t}'][part] - from_inv({k: r['uni'][k][part] for k in ('xx', 'xxyy', 'xy')}, tt_basis(DIRS[dn], 4)[t], tt_basis(DIRS[dn], 4)[t])) / Q ** 2)
        out[f'{dn}_{t}'] = dict(K_t=kt, K_s=ks, speed=float(np.sqrt(ks / kt)) if ks > 0 and kt > 0 else None, uniform=Ut(dn, t))
    out['axial'] = {t: Kt('100', t) for t in ('p', 'x')}
    if not smooth:
        out['K_N'] = comb(mu, L, lambda r: (r['lapse']['x'][part] - r['lapse']['uni'][part]) / Q ** 2)
        out['KT_over_KN_plus'] = 2 * out['axial']['p'] / out['K_N']
        out['imag'] = max(max(v['imag'] for v in r['uni'].values()) for r in R.values())
    return out


main = {f'{mu:g}': coeffs(mu, 16) for mu in MUS}
smooth = {f'{mu:g}': coeffs(mu, 16, True) for mu in MUS}
g12 = {f'{mu:g}': coeffs(mu, 12) for mu in MUS}; g20 = {'0.1': coeffs(0.1, 20)}
flat = lambda c: [c[k][x] for k in [f'{a}_{b}' for a, b in SPATIAL] for x in ('K_t', 'K_s')] + [c['axial']['p'], c['axial']['x'], c['K_N']]
rel = lambda a, b: max(abs(x / y - 1) for x, y in zip(flat(a), flat(b)))
S1 = dict(a=CH['a_unmapped_vs_GC106'], b=CH['b_boson_identity'], c12=({mu: rel(main[mu], g12[mu]) for mu in main if g12[mu]}),
          c20=(rel(g20['0.1'], main['0.1']) if g20['0.1'] else None), imag=max(c['imag'] for c in main.values() if c))
S1['pass'] = bool(S1['a'] <= 1e-12 and S1['b'] <= 1e-12 and len(S1['c12']) == 3 and max(S1['c12'].values()) <= 0.02 and S1['c20'] is not None and S1['c20'] <= 0.01 and S1['imag'] <= 1e-12)
P1 = {mu: dict(min_coeff=min(flat(c)), all_positive=bool(min(flat(c)) > 0)) for mu, c in main.items()}; P1['pass'] = bool(all(v['all_positive'] for v in P1.values()))
dev = {mu: {f'{a}_{b}': (abs(c[f'{a}_{b}']['speed'] - 1) if c[f'{a}_{b}']['speed'] else None) for a, b in SPATIAL} for mu, c in main.items()}
P2 = dict(dev=dev); ok = P1['pass']
for a, b in SPATIAL:
    d = [dev[f'{mu:g}'][f'{a}_{b}'] for mu in MUS]
    ok = ok and all(x is not None for x in d) and d[0] > d[1] > d[2] and d[2] <= 0.03
P2['pass'] = bool(ok)
sc = {mu: dict(Kplus_over_mu2=main[mu]['axial']['p'] / float(mu) ** 2, KN_over_mu2=main[mu]['K_N'] / float(mu) ** 2) for mu in main}
P3 = dict(scaling=sc, rel_plus=abs(sc['0.1']['Kplus_over_mu2'] / sc['0.2']['Kplus_over_mu2'] - 1), rel_N=abs(sc['0.1']['KN_over_mu2'] / sc['0.2']['KN_over_mu2'] - 1))
P3['pass'] = bool(P1['pass'] and P3['rel_plus'] <= 0.10 and P3['rel_N'] <= 0.10)
P4 = dict(ratio={mu: c['KT_over_KN_plus'] for mu, c in main.items()}); P4['pass'] = bool(P1['pass'] and abs(main['0.1']['KT_over_KN_plus'] - 0.25) <= 0.025)
s1 = smooth['0.1']; P5 = {}
for a, b in SMOOTH_SP:
    k = f'{a}_{b}'; P5[k] = dict(K_t=s1[k]['K_t'], K_s=s1[k]['K_s'], speed=s1[k]['speed'], centre=main['0.1'][k]['speed'],
                                rel=(s1[k]['speed'] / main['0.1'][k]['speed'] - 1) if s1[k]['speed'] and main['0.1'][k]['speed'] else None)
P5['pass'] = bool(all(v['K_t'] > 0 and v['K_s'] > 0 and v['rel'] is not None and abs(v['rel']) <= 0.02 for v in P5.values() if isinstance(v, dict)))
out = dict(S1=S1, P1=P1, P2=P2, P3=P3, P4=P4, P5=P5, main=main, smooth=smooth, grid12=g12, grid20=g20, cpu_h=sum(r['cpu_s'] for r in R.values()) / 3600)
(OUT / 'EX-GC108_results.json').write_text(json.dumps(out, indent=1, default=str) + '\n')
for k in ('S1', 'P1', 'P2', 'P3', 'P4', 'P5'): print(k, 'pass' if out[k]['pass'] else 'FAIL', json.dumps({a: b for a, b in out[k].items() if a != 'pass'}, default=str)[:900])
for nm, d in (('centre', main), ('smooth', smooth)):
    for mu, c in d.items():
        print(nm, mu, {k: ({a: (round(b, 6) if isinstance(b, float) else b) for a, b in v.items()} if isinstance(v, dict) and k != 'uniform_inv' else (round(v, 6) if isinstance(v, float) else '')) for k, v in c.items() if k != 'uniform_inv'})
print('cpu_h', out['cpu_h'])

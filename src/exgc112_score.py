"""EX-GC112 scorer (frozen predictions in spec/EX-GC112_plan.md) -> results/EX-GC112/EX-GC112_results.json.
Uniform and q = 0.02 responses at mu = 0.05 come from GC111's records. Our construction; not LaViolette's Model G
and not Chain Theory."""
import json, sys
from pathlib import Path
import numpy as np
sys.path.insert(0, str(Path(__file__).resolve().parent))
from exgc104 import tt_basis, from_inv, DIRS
from exgc108 import SPATIAL
ROOT = Path(__file__).resolve().parents[1]; OUT = ROOT / 'results/EX-GC112'
SPEC_A = ((1.0, +1), (3.0, +1), (np.sqrt(5.0), -2)); INVK = ('xx', 'xxyy', 'xy')
CONT = dict(Kp=0.00776931, Kx=0.00776931, KN=0.0621545)            # Codex GC108 review, per mu^2
k6 = lambda m: round(m, 6)
U, T, N, S = {}, {}, {}, {}                                         # uniform (inv, lapse); temporal inv; lapse; spatial
for p in (ROOT / 'results/EX-GC111/records').glob('*.json'):
    r = json.loads(p.read_text()); k = (k6(r['m']), r['L'])
    U[k] = ({i: r['uni'][i]['Pi'] for i in INVK}, r['lapse']['uni']['Pi'])
    T[k + (0.02,)] = {i: r['tim'][i]['Pi'] for i in INVK}; N[k + (0.02,)] = r['lapse']['x']['Pi']
    S[k + (0.02,)] = {c: r['spa'][c]['Pi'] for c in r['spa']}
IMAG = 0.0
for p in (OUT / 'records').glob('*.json'):
    r = json.loads(p.read_text()); k = (k6(r['m']), r['L']); kq = k + (r['q'],)
    if r['kind'] == 'uni': U[k] = ({i: r['inv'][i]['Pi'] for i in INVK}, r['lapse']['Pi']); IMAG = max(IMAG, *(v['imag'] for v in r['inv'].values()), r['lapse']['imag'])
    elif r['kind'] == 'tim': T[kq] = {i: r['inv'][i]['Pi'] for i in INVK}; IMAG = max(IMAG, *(v['imag'] for v in r['inv'].values()))
    elif r['kind'] == 'lapse': N[kq] = r['lapse']['Pi']; IMAG = max(IMAG, r['lapse']['imag'])
    else: S[kq] = {c: r[c]['Pi'] for c in ('111_x', '110_p', '110_x')}; IMAG = max(IMAG, *(r[c]['imag'] for c in ('111_x', '110_p', '110_x')))
BA = tt_basis(DIRS['100'], 4)


def K(mu, L, q):
    keys = [(k6(f * mu), L) for f, _ in SPEC_A]; ws = [w for _, w in SPEC_A]
    if not all(k + (q,) in T and k + (q,) in N and k in U for k in keys): return None
    Qt = {i: sum(w * (T[k + (q,)][i] - U[k][0][i]) for w, k in zip(ws, keys)) / q ** 2 for i in INVK}
    out = dict(Kp=from_inv(Qt, BA['p'], BA['p']), Kx=from_inv(Qt, BA['x'], BA['x']),
               KN=sum(w * (N[k + (q,)] - U[k][1]) for w, k in zip(ws, keys)) / q ** 2)
    out['oneG'] = 2 * out['Kp'] / out['KN']
    for dn, t in SPATIAL:
        e = tt_basis(DIRS[dn], 4)[t]; c = f'{dn}_{t}'; out[c + '_Kt'] = from_inv(Qt, e, e)
        if all(k + (q,) in S for k in keys): out[c + '_Ks'] = sum(w * (S[k + (q,)][c] - from_inv(U[k][0], e, e)) for w, k in zip(ws, keys)) / q ** 2
    return out


rich = lambda a, b, r=4: (r * b - a) / (r - 1)                       # K(q), K(q/2) -> q -> 0 (r = 4); r = 16 for q/4
lim = lambda Ka, Kb, r=4: {k: rich(Ka[k], Kb[k], r) for k in ('Kp', 'Kx', 'KN')}
res = dict(secant={})
for mu, L, qs in ((0.05, 28, (0.02, 0.005, 0.0025)), (0.05, 24, (0.02, 0.0025)), (0.1, 20, (0.02, 0.01, 0.005))):
    res['secant'][f'{mu:g}_L{L}'] = {f'{q:g}': K(mu, L, q) for q in qs}
s5 = res['secant']['0.05_L28']; s4 = res['secant']['0.05_L24']; s1 = res['secant']['0.1_L20']
L5 = lim(s5['0.005'], s5['0.0025']); L5b = lim(s5['0.02'], s5['0.005'], 16); L4 = lim(s4['0.02'], s4['0.0025'], 64)
for d in (L5, L5b, L4): d['oneG'] = 2 * d['Kp'] / d['KN']
S1 = dict(imag=IMAG, rich_consistency={k: abs(L5b[k] / L5[k] - 1) for k in ('Kp', 'KN')}, grid_24_28={k: abs(L4[k] / L5[k] - 1) for k in ('Kp', 'KN')})
S1['pass'] = bool(IMAG <= 1e-12 and max(S1['rich_consistency'].values()) <= 0.003 and max(S1['grid_24_28'].values()) <= 0.003)
P1 = dict(oneG=L5['oneG'], oneG_secant_q002=s5['0.02']['oneG']); P1['pass'] = bool(abs(L5['oneG'] - 0.25) <= 0.003)
P2 = dict(vs_continuum={k: L5[k] / 0.05 ** 2 / CONT[k] - 1 for k in CONT}); P2['pass'] = bool(all(abs(v) <= 0.015 for v in P2['vs_continuum'].values()))
if all(s1.values()):
    L1 = lim(s1['0.01'], s1['0.005']); L1['oneG'] = 2 * L1['Kp'] / L1['KN']
    P3 = dict(oneG=L1['oneG'], vs_continuum={k: L1[k] / 0.1 ** 2 / CONT[k] - 1 for k in CONT})
    P3['pass'] = bool(abs(L1['oneG'] - 0.25) <= 0.005 and all(abs(v) <= 0.03 for v in P3['vs_continuum'].values()))
else: L1 = None; P3 = dict(pass_=None, note='incomplete (in-run stop)'); P3['pass'] = False
spd = {}
for dn, t in SPATIAL:
    c = f'{dn}_{t}'
    if c + '_Ks' in s5['0.005']:
        kt = rich(s5['0.02'][c + '_Kt'], s5['0.005'][c + '_Kt'], 16); ks = rich(s5['0.02'][c + '_Ks'], s5['0.005'][c + '_Ks'], 16)
        spd[c] = dict(q0=float(np.sqrt(ks / kt)), q002=float(np.sqrt(s5['0.02'][c + '_Ks'] / s5['0.02'][c + '_Kt'])), q0005=float(np.sqrt(s5['0.005'][c + '_Ks'] / s5['0.005'][c + '_Kt'])))
P4 = dict(speeds=spd); P4['pass'] = bool(len(spd) == 3 and all(abs(v['q0'] - 1) <= 0.005 for v in spd.values()))
qcorr = {k: s5['0.02'][k] / L5[k] - 1 for k in ('Kp', 'Kx', 'KN')}
out = dict(S1=S1, P1=P1, P2=P2, P3=P3, P4=P4, limit_mu005_L28=L5, limit_mu005_L28_from002=L5b, limit_mu005_L24=L4, limit_mu01_L20=L1,
           q002_relative_excess=qcorr, cpu_h=sum(json.loads(p.read_text())['cpu_s'] for p in (OUT / 'records').glob('*.json')) / 3600, **res)
(OUT / 'EX-GC112_results.json').write_text(json.dumps(out, indent=1, default=float) + '\n')
for k in ('S1', 'P1', 'P2', 'P3', 'P4'): print(k, 'pass' if out[k]['pass'] else 'FAIL', json.dumps({a: b for a, b in out[k].items() if a != 'pass'}, default=float))
print('L5', L5); print('L1', L1); print('q-excess', qcorr); print('cpu_h', out['cpu_h'])
for nm, d in res['secant'].items(): print(nm, {q: (round(v['oneG'], 5) if v else None) for q, v in d.items()})

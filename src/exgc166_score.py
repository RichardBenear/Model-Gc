"""EX-GC166 scorer and recomputation of the n=16 bound optimum (fresh slab determinant at the optimum's exact
(w, theta_in), shooting solver for the level, no interpolation). Our construction. -> exgc166_score.json"""
import os
for k in ('OPENBLAS_NUM_THREADS', 'MKL_NUM_THREADS', 'OMP_NUM_THREADS'):
    os.environ[k] = '1'
import json, sys
from pathlib import Path
import numpy as np
sys.path.insert(0, str(Path(__file__).resolve().parent))
import exgc166 as X
import exgc166_bag as C

D = C.D
A, B = C.A, C.Bj
Cj = json.loads((D / 'exgc166_C.json').read_text())
out = {}
# H1
Zpi = {r['n']: r['Z'] for r in A['Z'] if abs(r['theta'] - np.pi) < 1e-12}
Pi0 = {r['n']: r['Pi0'] for r in A['Z'] if abs(r['theta'] - np.pi) < 1e-12}
out['H1'] = dict(Z_pi=Zpi, pass_=all(z > 0 for z in Zpi.values()))
# diagnostic: vacuum choice
th = np.array(A['thetaV'])
out['vacuum'] = {n: dict(argmin_theta_over_pi=float(th[np.argmin(A['V'][n])] / np.pi), V0_minus_Vpi=A['V'][n][0],
                         Vpp_pi=Pi0[int(n)]) for n in A['V']}
# H2
ten = Cj['tension']
h2 = [t for t in ten if t['w'] <= 3]
out['H2'] = dict(n_entries=len(h2), n_exact_below=sum(t['sigma_exact'] < t['sigma_GE'] for t in h2),
                 ratio_range=[min(t['sigma_exact'] / t['sigma_GE'] for t in h2), max(t['sigma_exact'] / t['sigma_GE'] for t in h2)],
                 by_n={n: [min(t['sigma_exact'] / t['sigma_GE'] for t in h2 if t['n'] == n),
                           max(t['sigma_exact'] / t['sigma_GE'] for t in h2 if t['n'] == n)] for n in (4, 8, 16)})
out['H2']['pass_'] = out['H2']['n_exact_below'] == out['H2']['n_entries']
# H3, H4, H5
rows = Cj['rows']
get = lambda n, N, k: next(r for r in rows if r['n'] == n and r['N'] == N and r['kind'] == k)
bound = lambda r: r['E'] < r['N'] * r['m_inf'] * (1 - 1e-3)
h3 = {n: dict(bound=bound(get(n, 8, 'exact')), runaway=get(n, 8, 'exact')['R_at_grid_edge']) for n in (4, 8, 16)}
out['H3'] = dict(per_ring=h3, literal_pass=sum(v['bound'] for v in h3.values()) >= 2,
                 genuine_bags=sum(v['bound'] and not v['runaway'] for v in h3.values()))
h4 = []
for n in (4, 8, 16):
    for N in C.NF:
        e, g = get(n, N, 'exact'), get(n, N, 'GE')
        if bound(e) or bound(g):
            h4.append(dict(n=n, N=N, bind_exact=1 - e['ratio'], bind_GE=1 - g['ratio'], ok=1 - e['ratio'] >= 1 - g['ratio']))
out['H4'] = dict(rows=h4, pass_=all(r['ok'] for r in h4))
h5 = [dict(n=r['n'], N=r['N'], kind=r['kind'], R=r['R'], w=r['w'], ok=r['R'] >= 3 and r['R'] >= 2 * r['w'],
           runaway=r['R_at_grid_edge']) for r in rows if bound(r)]
out['H5'] = dict(rows=h5, pass_=all(r['ok'] for r in h5))
# gates
out['G1'] = dict(rows=B['G1'], pass_=all(g['rel'] < 1e-4 for g in B['G1']))
g2 = []
for g in B['G2']:
    Zs, Vs = C.tables(g['n'])
    s = C.sigma_GE(g['n'], 8.0, 0.9 * np.pi, Zs, Vs)
    g2.append(dict(n=g['n'], exact=g['sigma'], GE=s, rel=abs(g['sigma'] - s) / abs(s)))
out['G2'] = dict(rows=g2, pass_=all(r['rel'] < 0.02 for r in g2))
out['G3'] = dict(value=B['G3'], pass_=B['G3'] < 1e-10)
out['G4'] = dict(**B['G4'], pass_=B['G4']['rel'] < 1e-3)
out['G5'] = dict(**B['G5'], pass_=B['G5']['rel'] < 1e-4)
out['G6'] = dict(**Cj['G6'], pass_=Cj['G6']['rel'] < 1e-3)
# recomputation of the n=16, N=8 exact optimum
r = get(16, 8, 'exact')
s = X.Slab(160, 32)
Vpi, Vin = s.W_profile(16, np.full(160, np.pi)) / 160, s.W_profile(16, np.full(160, r['theta_in'])) / 160
prof, _ = s.profile(r['w'], r['theta_in'], 24.0)
sig = 0.5 * (s.W_profile(16, prof) - 160 * Vpi - 48 * (Vin - Vpi))
e0 = C.eps0(16, r['R'], r['w'], r['theta_in'], 'shoot')
E = 8 * e0 + 16 * (4 * np.pi * r['R'] ** 2 * sig + 4 * np.pi / 3 * r['R'] ** 3 * (Vin - Vpi))
out['recompute_n16_N8'] = dict(sigma_direct=sig, eps0_shoot=e0, E=E, ratio=E / (8 * r['m_inf']), ratio_main=r['ratio'],
                              diff=abs(E / (8 * r['m_inf']) - r['ratio']))
out['cpu_s_total_stages'] = A['cpu_s'] + B['cpu_s'] + Cj['cpu_s']
(D / 'exgc166_score.json').write_text(json.dumps(out, indent=1, default=float))
for k, v in out.items():
    print(k, json.dumps(v, default=float)[:400])

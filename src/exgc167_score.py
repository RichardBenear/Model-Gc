"""EX-GC167 scores against the frozen forecasts and gates (spec/EX-GC167_plan.md). Reads the stage records.
-> results/EX-GC167/exgc167_score.json. Our construction."""
import json, sys
from pathlib import Path
import numpy as np
sys.path.insert(0, str(Path(__file__).resolve().parent))
import exgc167 as P

D = P.D
s1 = json.loads((D / 'exgc167_s1_n16.json').read_text())
s24 = json.loads((D / 'exgc167_s1_n24.json').read_text())
s3 = json.loads((D / 'exgc167_s3_n16.json').read_text())
rc = json.loads((D / 'exgc167_recompute.json').read_text())
b = P.Bag(16)
F = 8 * b.minf
veff = np.array(s3['main']['vals'])
e_fd, e_sh = b.parts(veff)[0], b.parts(veff, solver='shoot')[0]
u = s3['u']
u_G5 = 8 * abs(e_fd - e_sh) / F                    # plan: u includes the numerical gate spreads G3-G6 (G5 added here)
U = u['u'] + u_G5
B = s3['main']['B']
st = s3['stability']; sh = s3['main']['shape']; g = [x['g'] for x in s3['geometry'] if x['k'] == 31]
gt = s3['gates']
sc = dict(
    F1=dict(B=B, u=U, u_parts=dict(geometry=u['geometry'], shape=u['shape'], G6_G3=u['numerical'], G5=u_G5),
            ratio=B / U, pass_=bool(B > 3 * U)),
    F2=dict(B_rho1=s3['B_of_rho']['1.0'], pass_=bool(s3['B_of_rho']['1.0'] > 0.005)),
    F3=dict(R_half=sh['R_half'], dev85_over_pi=abs(sh['theta85'] - np.pi) / np.pi, scaling=st['scaling'],
            pass_=bool(sh['R_half'] < 60 and abs(sh['theta85'] - np.pi) < 0.01 * np.pi
                       and st['scaling']['0.8'] > 1e-4 and st['scaling']['1.25'] > 1e-4)),
    F4=dict(min_eig=min(st['hess_eigs']), pinned_min_dE=min(p['dE_inward'] for p in st['pinned']),
            pass_=bool(min(st['hess_eigs']) > 0 and all(p['dE_inward'] > 0 for p in st['pinned']))),
    F5=dict(E8=s3['fission']['E8'], twoE4=2 * s3['fission']['E4'], pass_=bool(s3['fission']['E8'] < 2 * s3['fission']['E4'])),
    F6=dict(g=g, pass_=bool(all(0.97 <= x <= 1.03 for x in g))),
    F7=dict(ratios_N8=[(r['rho'], r['ratio']) for r in s24['rows'] if r['N'] == 8],
            pass_=bool(any(r['ratio'] < 1 - 1e-3 for r in s24['rows'] if r['N'] == 8))),
    G1=dict(record=s3['G1']['record_ratio'], recomputed=s3['G1']['recomputed_ratio'], V_only=s3['G1']['reoptimized_w_le_6'],
            pass_=bool(abs(s3['G1']['record_ratio'] - 0.96222) < 1e-5 and abs(s3['G1']['reoptimized_w_le_6'] - 0.9946) < 5e-5)),
    G2=dict(free=1 - s3['B_of_rho']['1.0'], fermi_desk=0.98908, pass_=bool(1 - s3['B_of_rho']['1.0'] <= 0.98908 + 1e-5)),
    G3=dict(rel=gt['G3'], pass_=bool(gt['G3'] < 1e-3)),
    G4=dict(rel=gt['G4'], tail=gt['G4_tail'], pass_=bool(gt['G4'] < 1e-3 and gt['G4_tail'] < 1e-4)),
    G5=dict(rel=gt['G5'], pass_=bool(gt['G5'] < 1e-3)),
    G6=dict(dE_over_Nminf=gt['G6'], pass_=bool(gt['G6'] < 1e-4)),
    G7=dict(rels=[x['rel'] for x in gt['G7']], pass_=bool(all(x['rel'] < 1e-2 for x in gt['G7']))),
    recompute=dict(B_main=rc['B_main'], B_rho1=rc['B_rho1'], rho_eff=rc['rho_eff'], g=rc['g'],
                   dB_main=abs(rc['B_main'] - B), dB_rho1=abs(rc['B_rho1'] - s3['B_of_rho']['1.0'])))
for k, v in sc.items():
    print(k, v)
(D / 'exgc167_score.json').write_text(json.dumps(sc, indent=1))

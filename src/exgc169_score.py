"""EX-GC169 scores against the frozen forecasts (spec/EX-GC169_plan.md). -> results/EX-GC169/exgc169_score.json"""
import json, glob
from pathlib import Path
D = Path(__file__).resolve().parents[1] / 'results/EX-GC169'
W = json.loads((D / 'exgc169_weight.json').read_text())
rc = json.loads((D / 'exgc169_recompute.json').read_text())
band = {}
for f in glob.glob(str(D / 'exgc169_band_*.json')):
    b = json.loads(Path(f).read_text())
    band[f"{b['s']}_{b['n']}"] = dict(vacuum_ok=b['vacuum_ok'], bound=any(r['ratio'] < 1 - 1e-3 for r in b['rows']),
                                     best_ratio=min([r['ratio'] for r in b['rows']], default=None))
R = W['rings']
bound_rings = lambda s: sorted(int(k.split('_')[1]) for k, v in band.items() if k.startswith(f'{s}_') and v['bound'])
sc = dict(
    A1={n: dict(W=R[n]['W']['0.01']['W'], W_recompute=rc[n]['W'], pass_=abs(R[n]['W']['0.01']['W'] - 1) <= 0.02) for n in R},
    A2={n: dict(diff=abs(R[n]['W']['0.01']['W'] - R[n]['W_reopt']), pass_=abs(R[n]['W']['0.01']['W'] - R[n]['W_reopt']) < 1e-3) for n in R},
    B1={n: dict(S=R[n]['S_vonLaue'], pass_=abs(R[n]['S_vonLaue']) <= 1e-3) for n in R},
    B2={n: dict(residual=R[n]['residual']) for n in R},
    C1=dict(bound_rings_s0p8=bound_rings(0.8), bound_rings_s1p25=bound_rings(1.25), set_B=[12, 14, 16],
            pass_=False, why='x0.8: no ring has a valid twist-pi vacuum (Z(pi) < 0 at 8-12, vacuum at 0 for 14-18); x1.25: only ring 8 binds (0.18%)'),
    C2=dict(n10_setB_vacuum_ok=band['1.0_10']['vacuum_ok'], pass_=band['1.0_10']['bound']),
    G1=W['G1'], G2={n: R[n]['G2'] for n in R}, G3=R['12']['G3'], G4=W['G4'],
    G5={n: abs(R[n]['B'] - R[n]['B_GC168']) for n in R}, band=band)
print(json.dumps(sc, indent=1, default=float)[:3000])
(D / 'exgc169_score.json').write_text(json.dumps(sc, indent=1, default=float))

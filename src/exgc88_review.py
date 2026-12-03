"""EX-GC88 post-review tables (Codex 88 review): K_tot intervals widened only by the same-mass comparator error,
and the implied G = 1/(4 pi K_tot) with K_tot = 3 K_s + K_f at L = 32. Reads committed records only."""
import json, math, pathlib
P = pathlib.Path(__file__).resolve().parents[1] / 'results/EX-GC88/EX-GC88_results.json'
d = json.loads(P.read_text()); st, KS, g3 = d['stiff'], d['KS'], d['G3']; out = {}
for m in ('0', '0.2', '0.5'):
    for pres in ('A', 'B'):
        vals = [3 * KS[L] + st[f'{pres}_m{m}_L{L}'][nm] for L in ('24', '32') for nm in ('fit3', 'slope1', 'fit0')]
        err = g3[f'{pres}_m{m}']['maxabs']; dk = err / st[f'{pres}_m{m}_L32']['kh1']
        K = 3 * KS['32'] + st[f'{pres}_m{m}_L32']['fit3']
        out[f'{pres}_m{m}'] = dict(same_mass_err=err, Ktot_same_mass=[min(vals) - dk, max(vals) + dk], Ktot32=K, G=1 / (4 * math.pi * K))
for m in ('0', '0.2', '0.5'): out[f'G_ratio_m{m}'] = out[f'A_m{m}']['G'] / out[f'B_m{m}']['G']
d['review'] = out; P.write_text(json.dumps(d, indent=1, default=float) + '\n')
for k, v in out.items(): print(k, v)

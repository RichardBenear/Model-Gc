"""EX-GC87 aggregation step (was run inline after src/exgc87.py; committed here after the Codex review so the
summary block in results/EX-GC87/EX-GC87_results.json is reproducible from the repository). Unchanged logic.
Our construction; not LaViolette's Model G and not Chain Theory.

  python src/exgc87_summary.py
"""
import json
from pathlib import Path
P = Path(__file__).resolve().parents[1] / 'results/EX-GC87/EX-GC87_results.json'


def main():
    r = json.loads(P.read_text()); st = r['stiff']; KS = {int(k): v for k, v in r['KS'].items()}; summ = {}
    for m in ('0', '0.2', '0.5'):
        vals = []
        for L in (24, 32):
            s = st[f'm{m}_L{L}']
            for name, K in (('fit3', s['fit3']['K']), ('slope1', s['slope1']), ('fit0', s['fit0']['K'])):
                vals.append((L, name, 3 * KS[L] + K, K))
        c2 = max(v['absdiff'] for v in r['C2'].values())       # NB (Codex): added to K without the k^2 divisor
        s32 = st[f'm{m}_L32']; comb = [3 * sa + row['Pi_ren'] for sa, row in zip(r['scalar_axis_L32'], s32['rows'])]
        summ[m] = dict(Kf_fit3={L: st[f'm{m}_L{L}']['fit3']['K'] for L in (16, 24, 32)}, a_rel=s32['fit3']['a'] / abs(s32['eps2']),
                       F4=abs(st[f'm{m}_L32']['fit3']['K'] - st[f'm{m}_L24']['fit3']['K']) / st[f'm{m}_L32']['fit3']['K'],
                       Ktot_interval=[min(v[2] for v in vals) - c2, max(v[2] for v in vals) + c2], kappa=s32['fit3']['K'] / (4 * KS[32]),
                       nstar=None, min_comb=min(comb), min_fermion=s32['min_Pi_ren'],
                       heldout=dict(fit3=s32['fit3']['pred4'], fit0=s32['fit0']['pred4'], actual=s32['rows'][3]['Pi_ren']),
                       maxC3=max(x['C3'] for x in s32['rows']), estimators=vals)
        print(m, summ[m]['Ktot_interval'], summ[m]['min_comb'])
    r['summary'] = summ; P.write_text(json.dumps(r, indent=1, default=float) + '\n')


if __name__ == '__main__':
    main()

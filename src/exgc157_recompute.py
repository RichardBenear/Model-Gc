"""EX-GC157 recompute: even parts from the chunk TOTALS (other route than the scorer's block-by-block differences),
with exact rational arithmetic so the totals' size (~1e6) costs no precision.  Compared with scores.json.
CVM, our construction."""
import json, glob, os
from fractions import Fraction
from pathlib import Path
ROOT = Path(__file__).resolve().parents[1]; OUT = Path(os.environ.get('GC157_OUT', ROOT / 'results/EX-GC157'))
W = {0.3: Fraction(1), 0.6: Fraction(-2), 0.9: Fraction(9, 7), 1.2: Fraction(-2, 7)}


def main():
    S = json.loads((OUT / 'scores.json').read_text()); out = {}
    for n in (2, 4, 8, 16):
        ld = {}
        for f in glob.glob(str(OUT / f'records/B{n}_*.json')):
            r = json.loads(Path(f).read_text()); k = (r['task'][1], r['task'][2])
            for m, v in r['logdet'].items(): ld[(k, m)] = ld.get((k, m), Fraction(0)) + Fraction(v)
        tot = Fraction(0)
        for m, w in W.items():
            for sg in (1, -1):
                mm = str(round(sg * m / n, 6))
                for ch, c in (('cos2', 1), ('sin2', 1), ('cos1', -1), ('sin1', -1)):
                    tot += Fraction(1, 2) * w * c * (ld[((ch, 0.01), mm)] + ld[((ch, -0.01), mm)] - 2 * ld[(('flat', 0.0), mm)]) * 10000
        out[f'1/{n}'] = dict(even=float(tot), diff=float(tot) - S['by_a'][f'1/{n}']['even'])
    (OUT / 'recompute.json').write_text(json.dumps(out, indent=1) + '\n'); print(json.dumps(out, indent=1))


if __name__ == '__main__': main()

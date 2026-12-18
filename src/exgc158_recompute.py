"""EX-GC158 recompute: even parts from the chunk TOTALS in exact rational arithmetic (other route than the scorer's
block-by-block differences), compared with scores.json.  CVM, our construction."""
import json, glob, os
from fractions import Fraction
from pathlib import Path
ROOT = Path(__file__).resolve().parents[1]; OUT = Path(os.environ.get('GC158_OUT', ROOT / 'results/EX-GC158'))
W = {0.3: Fraction(1), 0.6: Fraction(-2), 0.9: Fraction(9, 7), 1.2: Fraction(-2, 7)}
INV = {'F64': 8, 'F128': 8, 'F256': 8, 'C32': 4, 'C64': 4, 'C128': 4, 'C256': 4}


def main():
    S = json.loads((OUT / 'scores.json').read_text()); out = {}
    for name, inv in INV.items():
        ld = {}
        for f in glob.glob(str(OUT / f'records/{name}_*.json')):
            r = json.loads(Path(f).read_text())
            for m, v in r['logdet'].items(): ld[(r['task'][1], m)] = ld.get((r['task'][1], m), Fraction(0)) + Fraction(v)
        tot = Fraction(0)
        for m, w in W.items():
            for sg in (1, -1):
                mm = str(round(sg * m / inv, 6))
                tot += Fraction(1, 2) * w * 2 * (2 * (ld[('cos2', mm)] - ld[('flat', mm)]) - 2 * (ld[('cos1', mm)] - ld[('flat', mm)])) * 10000
        Lp = int(name[1:]) // inv; out[name] = dict(even=float(tot), diff=float(tot) - S[name[0]][str(Lp)]['even'])
    (OUT / 'recompute.json').write_text(json.dumps(out, indent=1) + '\n'); print(json.dumps(out, indent=1))


if __name__ == '__main__': main()

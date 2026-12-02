"""EX-GC81 (exploratory): crossing the weak-field and continuum limits of the moving knot-pair force.
Plan: spec/EX-GC81_plan.md. Reuses exgc80/exgc79's measurement and 80's stage-2 (tightened) knots unchanged.
Reference matter model, not Model Gc. Our construction; not LaViolette's Model G and not Chain Theory.

  python src/exgc81.py <part> <h> <job> <d> <Lm> <G>        (field box 16.2)
"""
import sys
from pathlib import Path
sys.path.insert(0, str(Path(__file__).resolve().parent))
import exgc80 as A
ROOT = Path(__file__).resolve().parents[1]
A.knot_meta = lambda h, s: (ROOT / f'results/EX-GC79/rest_h{h:g}.json') if s == 0 else ROOT / f'results/EX-GC80/knot_h{h:g}_s{s}.json'
A.OUT = ROOT / 'results/EX-GC81'


def force(part, h, job, d, Lm, G):
    return A.force(part, h, 2, job, d, Lm, 16.2, G)


if __name__ == '__main__':
    a = sys.argv[1:]; force(a[0], float(a[1]), a[2], float(a[3]), float(a[4]), float(a[5]))

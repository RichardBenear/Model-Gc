"""EX-GC98 Stage A: Maxwell weights in the counted metric ds^2 = -N^2 dt^2 + N^-2 dx^2 (d spatial dims), canonical E = Pi,
derived symbolically from L = -1/4 sqrt(-g) F F, and the weights of the counting rules R1 (product of touched sites) and
R2 (two-cell coincidence, cell rate = geometric mean of its sites), for uniform N. Speed^2 = w_E w_B.
Our construction; not LaViolette's Model G and not Chain Theory."""
import json
from pathlib import Path
import sympy as sp

N, d, Ad, Fij = sp.symbols('N d Adot F_ij', positive=True)
sqrtg = N * N ** (-d); g00, gii = -N ** -2, N ** 2
L_E = -sp.Rational(1, 2) * sqrtg * g00 * gii * Ad ** 2          # -1/4 * 2 * sqrt(-g) g^00 g^ii F_0i^2
c = sp.simplify(L_E / (Ad ** 2 / 2)); Pi = sp.Symbol('Pi')
H_E = sp.simplify(Pi ** 2 / (2 * c))                              # Legendre transform, Pi = c Adot
L_B = -sp.Rational(1, 2) * sqrtg * gii * gii * Fij ** 2           # -1/4 * 2 sqrt(-g) g^ii g^jj F_ij^2 (one pair)
wE = sp.simplify(H_E / (Pi ** 2 / 2)); wB = sp.simplify(-L_B / (Fij ** 2 / 2))
out = {'covariant': dict(w_E=str(wE), w_B=str(wB), speed2=str(sp.simplify(wE * wB)))}
print('covariant: w_E =', wE, ' w_B =', wB, ' speed^2 =', sp.simplify(wE * wB))
rules = {'C': (wE, wB), 'R1': (N ** 2, N ** 4), 'R2': (N ** 2, (N ** 4) ** sp.Rational(1, 2))}
for D in (2, 3):
    row = {}
    for r, (a, b) in rules.items():
        a_, b_ = sp.simplify(a.subs(d, D)), sp.simplify(b.subs(d, D)); k = sp.simplify(sp.log(sp.sqrt(a_ * b_)) / sp.log(N))
        row[r] = dict(w_E=str(a_), w_B=str(b_), speed_exponent=str(k), bending_factor=str(k))
        print(f'd={D} {r}: w_E {a_}, w_B {b_}, speed N^{k}, bending x{k}')
    out[f'd={D}'] = row
# R2 vs C in d = 2: canonical rescaling E -> N^a E, B -> N^-a B maps (w_E, w_B) -> (w_E N^-2a, w_B N^2a)
a = sp.Symbol('a'); sol = sp.solve(sp.Eq(2 - 2 * a, 1), a)[0]
out['d2_rescaling_R2_to_C'] = dict(a=str(sol), w_B=str(sp.simplify(N ** 2 * N ** (2 * sol))))
print('d=2: R2 -> C by E -> N^%s E (w_B ->' % sol, out['d2_rescaling_R2_to_C']['w_B'], ')')
Path(__file__).resolve().parents[1].joinpath('results/EX-GC98').mkdir(parents=True, exist_ok=True)
(Path(__file__).resolve().parents[1] / 'results/EX-GC98/EX-GC98_stageA.json').write_text(json.dumps(out, indent=1) + '\n')

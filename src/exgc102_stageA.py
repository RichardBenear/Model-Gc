"""EX-GC102 Stage A: Einstein-Hilbert sqrt(-g) R on the counted metric family -e^{2f}dt^2 + e^{-2f}dx^2 (3+1), to second
order in f(t, x); f f_tt integrated by parts. Our construction; not LaViolette's Model G and not Chain Theory."""
import json
from pathlib import Path
import sympy as sp
t, x, y, z, e = sp.symbols('t x y z epsilon'); f = sp.Function('f')(t, x); X = [t, x, y, z]; phi = e * f
g = sp.diag(-sp.exp(2 * phi), sp.exp(-2 * phi), sp.exp(-2 * phi), sp.exp(-2 * phi)); gi = g.inv(); n = 4
Gam = [[[sum(gi[a, d] * (sp.diff(g[d, b], X[c]) + sp.diff(g[d, c], X[b]) - sp.diff(g[b, c], X[d])) for d in range(n)) / 2 for c in range(n)] for b in range(n)] for a in range(n)]
Ric = lambda b, c: sum(sp.diff(Gam[a][b][c], X[a]) - sp.diff(Gam[a][b][a], X[c]) + sum(Gam[a][a][d] * Gam[d][b][c] - Gam[a][c][d] * Gam[d][b][a] for d in range(n)) for a in range(n))
R = sum(gi[b, c] * Ric(b, c) for b in range(n) for c in range(n)); Lg = sp.simplify(sp.sqrt(-g.det()) * R)
L2 = sp.expand(sp.series(Lg, e, 0, 3).removeO().coeff(e, 2))
ft, fx, ftt = sp.diff(f, t), sp.diff(f, x), sp.diff(f, t, 2)
a = L2.coeff(f * ftt); b = L2.coeff(ft ** 2); c = L2.coeff(fx ** 2)
rest = sp.simplify(L2 - a * f * ftt - b * ft ** 2 - c * fx ** 2)
out = dict(L2=str(L2), ft2=str(b - a), fx2=str(c), rest=str(rest))           # f f_tt -> -f_t^2
out['S1_pass'] = bool(b - a == -6 and c == -2 and rest == 0)
Path(__file__).resolve().parents[1].joinpath('results/EX-GC102').mkdir(parents=True, exist_ok=True)
Path(__file__).resolve().parents[1].joinpath('results/EX-GC102/EX-GC102_stageA.json').write_text(json.dumps(out, indent=1) + '\n'); print(out)

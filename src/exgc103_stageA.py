"""EX-GC103 Stage A: Einstein-Hilbert sqrt(-g) R to second order for the TT stretch g = diag(-1, 1, e^{eps}, e^{-eps}),
eps(t, x); compared with GC102's N-mode result (-6 f_t^2 - 2 f_x^2) to fix the forecast K_T/K_N = 1/4.
Our construction; not LaViolette's Model G and not Chain Theory."""
import json
from pathlib import Path
import sympy as sp
t, x, y, z, e = sp.symbols('t x y z e'); f = sp.Function('f')(t, x); X = [t, x, y, z]
g = sp.diag(-1, 1, sp.exp(e * f), sp.exp(-e * f)); gi = g.inv(); n = 4
Gam = [[[sum(gi[a, d] * (sp.diff(g[d, b], X[c]) + sp.diff(g[d, c], X[b]) - sp.diff(g[b, c], X[d])) for d in range(n)) / 2 for c in range(n)] for b in range(n)] for a in range(n)]
Ric = lambda b, c: sum(sp.diff(Gam[a][b][c], X[a]) - sp.diff(Gam[a][b][a], X[c]) + sum(Gam[a][a][d] * Gam[d][b][c] - Gam[a][c][d] * Gam[d][b][a] for d in range(n)) for a in range(n))
R = sum(gi[b, c] * Ric(b, c) for b in range(n) for c in range(n)); L2 = sp.expand(sp.series(sp.simplify(sp.sqrt(-g.det()) * R), e, 0, 3).removeO().coeff(e, 2))
ft, fx = sp.diff(f, t), sp.diff(f, x)
# integrate by parts: f f_tt -> -f_t^2, f f_xx -> -f_x^2
L2p = sp.expand(L2.subs({f * sp.diff(f, t, 2): -ft ** 2}))
a_tt = L2.coeff(f * sp.diff(f, t, 2)); a_xx = L2.coeff(f * sp.diff(f, x, 2))
ct = L2.coeff(ft ** 2) - a_tt; cx = L2.coeff(fx ** 2) - a_xx
rest = sp.simplify(L2 - L2.coeff(ft ** 2) * ft ** 2 - L2.coeff(fx ** 2) * fx ** 2 - a_tt * f * sp.diff(f, t, 2) - a_xx * f * sp.diff(f, x, 2))
out = dict(L2=str(L2), ft2=str(ct), fx2=str(cx), rest=str(rest))
# static energies per (grad)^2 with the same 1/16 pi G: TT -> -cx, N -> 2 (GC102)
out['KT_over_KN_EH'] = str(sp.nsimplify(-cx / 2)); out['speed2'] = str(sp.nsimplify(-cx / ct))
Path(__file__).resolve().parents[1].joinpath('results/EX-GC103').mkdir(parents=True, exist_ok=True)
Path(__file__).resolve().parents[1].joinpath('results/EX-GC103/EX-GC103_stageA.json').write_text(json.dumps(out, indent=1) + '\n'); print(out)

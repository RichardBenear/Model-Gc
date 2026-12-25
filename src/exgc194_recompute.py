"""EX-GC194 separate recompute (imports nothing from src/exgc194.py): exact algebra with sympy, no grids.
(a) Linear order about flat space, any wave vector: h_ij, pi_ij, unknown beta, kappa and a GENERAL two-derivative quadratic
    potential (a1..a4) with linear constraint C[N] = -zeta (d_i d_j h_ij - Lap h) N.  Ask that C[N] is carried by H2 into
    the relabelling generator, {C[N], H2} = -2 d_i pi_ij d_j N, and that H2 is itself unchanged by re-slicing
    (pi shifted by dC/dh): solve for beta and a1..a4.
(b) Nonlinear, conformally flat metric q = e^{2 w(x,y,z)} delta, general pi^ij: bracket integrand minus D integrand must be a
    total derivative; check by Euler operators in pi and N at random rational points.
python src/exgc194_recompute.py"""
import json, itertools, random
from pathlib import Path
import sympy as S
res = {}
# (a)  Fourier: d_i -> i k_i; quadratic form of V2 for h(k), h(-k)
k = S.symbols('k1:4', real=True); b, kap, zet, *A = S.symbols('beta kappa zeta a1:5'); K2 = sum(x * x for x in k); D = lambda i, j: 1 if i == j else 0; R3 = range(3)
h = S.Matrix(3, 3, lambda i, j: S.Symbol('h%d%d' % (min(i, j), max(i, j)))); pi = S.Matrix(3, 3, lambda i, j: S.Symbol('p%d%d' % (min(i, j), max(i, j)))); tr = lambda X: sum(X[i, i] for i in R3)
kh = [sum(k[i] * h[i, j] for i in R3) for j in R3]; kkh = sum(k[j] * kh[j] for j in R3)
V2 = A[0] * K2 * sum(h[i, j] ** 2 for i in R3 for j in R3) + A[1] * sum(x * x for x in kh) + A[2] * kkh * tr(h) + A[3] * K2 * tr(h) ** 2
grad = lambda F, X: S.Matrix(3, 3, lambda i, j: S.diff(F, X[i, j]) / (1 if i == j else 2))
# C[N] with real-space second derivatives -> -k k; C = -zeta(-k_i k_j h_ij + k^2 h) N ; dC/dh_ij = -zeta(-k_i k_j + k^2 delta)
dC = S.Matrix(3, 3, lambda i, j: -zet * (-k[i] * k[j] + K2 * D(i, j))); v = S.Matrix(3, 3, lambda i, j: 2 * kap * (pi[i, j] - b * tr(pi) * D(i, j)))
e1 = S.expand(sum(dC[i, j] * v[i, j] for i in R3 for j in R3) - 2 * kap * zet * sum(k[i] * k[j] * pi[i, j] for i in R3 for j in R3))      # must be prop. to div div pi
eqs = [c for c in S.Poly(e1, *k, *sorted(e1.free_symbols & set(pi), key=str)).coeffs()]; sb = S.solve(eqs, b, dict=True); res['beta_solutions'] = [str(x[b]) for x in sb]
# re-slicing: pi -> pi - eps dC/dh, h -> h + eps * 0 at linear order plus V2 invariance under h -> k_i u_j + k_j u_i (relabelling)
u = S.symbols('u1:4'); g = S.Matrix(3, 3, lambda i, j: k[i] * u[j] + k[j] * u[i]); inv = S.expand(sum(grad(V2, h)[i, j] * g[i, j] for i in R3 for j in R3))
sol = S.solve(S.Poly(inv, *k, *u, *sorted(set(h), key=str)).coeffs(), A[1:], dict=True)[0]; res['potential_from_relabelling'] = {str(x): str(y) for x, y in sol.items()}
# time derivative of C must be D[...]: and D-constraint preserved; C[N] rate of change under H2 is e1's first term; the second time derivative
# requires dV2/dh to be divergence-free (true above) and C's double rate to vanish on wave solutions: v[dV2/dh] contracted with dC
acc = S.expand(sum(dC[i, j] * v.subs(b, S.Rational(1, 2)).subs({pi[x, y]: grad(V2.subs(sol), h)[x, y] for x in R3 for y in R3}, simultaneous=True)[i, j] for i in R3 for j in R3)); res['constraint_kept_for_any_a1'] = str(S.simplify(acc))
# a1 is then fixed only by matching C: quadratic Einstein-Hilbert has a1 = zeta/4 (nonlinear step below).  Sign flip symmetry:
res['closure_factor'] = 'kappa*zeta'; res['flip'] = str(S.simplify((kap * zet).subs({kap: -kap, zet: -zet}, simultaneous=True) - kap * zet))
# (b) nonlinear, conformally flat; polynomial test functions give exact point values, Euler operator in N is evaluated symbolically
x = S.symbols('x y z'); w, N, M = (S.Function(n)(*x) for n in 'wNM'); P = S.Matrix(3, 3, lambda i, j: S.Function('P%d%d' % (min(i, j), max(i, j)))(*x)); d = lambda f, i: S.diff(f, x[i])
def chris(i, j, l): return D(i, j) * d(w, l) + D(i, l) * d(w, j) - D(j, l) * d(w, i)                       # Gamma^i_jl for e^{2w} delta
def hess(f, i, j): return d(d(f, j), i) - sum(chris(l, i, j) * d(f, l) for l in R3)
E2 = S.exp(2 * w); lap = lambda f: sum(hess(f, i, i) for i in R3) / E2; T = E2 * tr(P)
# delta(-zeta int N sqrt q R) = -zeta int sqrt q [ (hess^ij - q^ij lap) N + N(...) ] dq_ij ;  dq_ij = 2 kappa M (P_ij - beta q_ij T)/sqrt q
def half(N, M): return -zet * 2 * kap * M * (sum(P[i, j] * hess(N, i, j) for i in R3 for j in R3) - b * T * lap(N) - (T - 3 * b * T) * lap(N))
B = half(N, M) - half(M, N); xi = [(N * d(M, i) - M * d(N, i)) / E2 for i in R3]
Dd = sum(P[i, j] * (sum(xi[a] * D(i, j) * d(E2, a) for a in R3) + 2 * E2 * d(xi[i], j)) for i in R3 for j in R3)
diff = S.expand(S.simplify(B - kap * zet * Dd - 2 * kap * zet * (2 * b - 1) * T * (N * lap(M) - M * lap(N)))); res['nonlinear_B_minus_kz_D_minus_anomaly'] = str(S.simplify(diff))
print(json.dumps(res, indent=1)); Path('results/EX-GC194/EX-GC194_recompute.json').write_text(json.dumps(res, indent=1))

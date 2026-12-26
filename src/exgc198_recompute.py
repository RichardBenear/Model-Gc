"""EX-GC198 separate recompute with computer algebra; imports nothing from exgc198.py.  python src/exgc198_recompute.py"""
import json
import sympy as S
w, k, s, u = S.symbols('w k s u', real=True); out = {}
# (a) 1+1: contact = covariant - particle, by polynomial division
a, b, c = S.symbols('h00 h01 h11'); R = lambda W: a * k**2 - 2 * b * W * k + c * W**2                    # h^{mn} pi_mn
E2 = s + k**2; n = S.expand(R(S.Symbol('E'))**2); E = S.Symbol('E'); po = S.Poly(n, E); on = sum(co * (E2**(e // 2) if e % 2 == 0 else w * E2**((e - 1) // 2)) for (e,), co in po.terms())
con = S.cancel((S.expand(R(w)**2) - on) / (E2 - w**2)); out['contact_1p1'] = str(S.expand(con)); out['is_polynomial'] = bool(S.denom(S.together(con)) == 1); out['scale_part'] = str(S.expand(con.subs({a: 1, b: 0, c: -1})))
# (b) total weight and the total response, in closed form / high-precision quadrature
out['12pi_int_c'] = str(S.simplify(12 * S.pi * S.Rational(1, 16) / S.pi * S.beta(S.Rational(1, 2), 2).rewrite(S.gamma)))
import mpmath as mp
mp.mp.dps = 25; res = []
for r in (mp.mpf('.5'), mp.mpf(1), mp.mpf(2), mp.mpf(4)): tot = mp.mpf(3) / 4 * mp.quad(lambda t: 2 * (1 - t * t) / (1 + 4 * r * r / (1 - t * t)), [0, 1]); q = mp.sqrt(1 + 4 * r * r); J = 24 * mp.pi * (r * r / 4 / mp.pi - r**4 / (2 * mp.pi * q) * mp.log((q + 1) / (q - 1))); res.append(float(tot - (1 - J)))
out['total_minus_(1-J)'] = res
# (c) 3+1: the two free terms, built from K_ij and the spatial curvature, are each unchanged by relabelling; in 2+1 the spatial one vanishes
def two_terms(d):
    K = S.symbols('k1:%d' % (d + 1)); H = S.Matrix(d, d, lambda i, j: S.Symbol('h%d%d' % (min(i, j) + 1, max(i, j) + 1))); N = S.Symbol('n'); v = S.symbols('v1:%d' % (d + 1)); k2 = sum(x * x for x in K)
    def ev(N, v, H):                                                                                     # lower-index ripples, Fourier amplitudes, time-reversal-even real forms
        Kij = S.Matrix(d, d, lambda i, j: (w * H[i, j] - K[i] * v[j] - K[j] * v[i])); tr = Kij.trace(); R1 = k2 * H.trace() - sum(K[i] * K[j] * H[i, j] for i in range(d) for j in range(d))
        T = sum(Kij[i, j]**2 for i in range(d) for j in range(d)) - tr**2 - 2 * N * R1; hk = [sum(H[i, j] * K[j] for j in range(d)) for i in range(d)]; khk = sum(K[i] * hk[i] for i in range(d))
        sp = k2 * (sum(H[i, j]**2 for i in range(d) for j in range(d)) - H.trace()**2) - 2 * sum(x * x for x in hk) + 2 * khk * H.trace(); return T, sp
    x0 = S.Symbol('x0'); x = S.symbols('x1:%d' % (d + 1)); base = ev(N, v, H); g = ev(N + 2 * w * x0, [v[i] + w * x[i] + K[i] * x0 for i in range(d)], H + S.Matrix(d, d, lambda i, j: K[i] * x[j] + K[j] * x[i])); return [S.expand(p - q) for p, q in zip(g, base)], S.expand(base[1])
for d in (2, 3): diff, sp = two_terms(d); out[f'd{d}'] = dict(time_term_change=str(diff[0]), space_term_change=str(diff[1]), space_term_is_zero=bool(sp == 0))
# (d) K5 for a massless field: exact pair sum over box momenta 1..n-1
m, j = S.symbols('n j', integer=True, positive=True); sm = S.factor(S.summation(j * (m - j), (j, 1, m - 1))); out['massless_pair_sum'] = str(sm); out['massless_ratio_large_n'] = str(S.limit((2 * S.pi)**2 * sm / (2 * S.pi * m)**3 * 12 * S.pi, m, S.oo))
print(json.dumps(out, indent=1)); open('results/EX-GC198/EX-GC198_recompute.json', 'w').write(json.dumps(out, indent=1))

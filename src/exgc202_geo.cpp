// EX-GC202: geodesic shooting for metrics that depend on x2 only (replaces the numpy loop of exgc139.logmap for near-flat metrics; same equation, same tabulated Christoffels).
// RK4 for x'' = -Gamma(x)(x',x'); Newton with the identity as Jacobian, which converges by a factor of order eps per step.  CVM, our construction.
#include <cmath>
#include <cstdint>
static void shoot(int nc, const int* comp, const double* tab, int M, double L, const double* x0, const double* v0, int ns, double* xo) {
    double h = 1.0 / ns, x[4], v[4], kx[4][4], kv[4][4];
    for (int a = 0; a < 4; a++) { x[a] = x0[a]; v[a] = v0[a]; }
    for (int s = 0; s < ns; s++) {
        for (int st = 0; st < 4; st++) {
            double c = st == 0 ? 0.0 : (st == 3 ? h : 0.5 * h), xs[4], vs[4];
            for (int a = 0; a < 4; a++) { xs[a] = x[a] + (st ? c * kx[st - 1][a] : 0.0); vs[a] = v[a] + (st ? c * kv[st - 1][a] : 0.0); }
            double t = xs[2] / L; t = (t - std::floor(t)) * M; int64_t i = (int64_t)t; if (i > M - 1) i = M - 1; double f = t - i, ac[4] = {0, 0, 0, 0};
            for (int q = 0; q < nc; q++) { const double* tb = tab + (int64_t)q * (M + 1) + i; ac[comp[3 * q]] -= ((1 - f) * tb[0] + f * tb[1]) * vs[comp[3 * q + 1]] * vs[comp[3 * q + 2]]; }
            for (int a = 0; a < 4; a++) { kx[st][a] = vs[a]; kv[st][a] = ac[a]; }
        }
        for (int a = 0; a < 4; a++) { x[a] += h / 6 * (kx[0][a] + 2 * kx[1][a] + 2 * kx[2][a] + kx[3][a]); v[a] += h / 6 * (kv[0][a] + 2 * kv[1][a] + 2 * kv[2][a] + kv[3][a]); }
    }
    for (int a = 0; a < 4; a++) xo[a] = x[a];
}
extern "C" void logmap4(int64_t n, const double* xa, const double* xb, int nc, const int* comp, const double* tab, int M, double L, int ns, int iters, double tol, double* v, double* res) {
    for (int64_t p = 0; p < n; p++) {
        double x1[4], *w = v + 4 * p, r = 0; for (int a = 0; a < 4; a++) w[a] = xb[4 * p + a] - xa[4 * p + a];
        for (int it = 0; it <= iters; it++) {
            shoot(nc, comp, tab, M, L, xa + 4 * p, w, ns, x1); r = 0;
            for (int a = 0; a < 4; a++) r = std::fmax(r, std::fabs(x1[a] - xb[4 * p + a]));
            if (!(r >= tol) || it == iters) break;
            for (int a = 0; a < 4; a++) w[a] -= x1[a] - xb[4 * p + a];
        }
        res[p] = r;
    }
}

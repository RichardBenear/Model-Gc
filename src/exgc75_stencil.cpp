// EX-GC75: 26B2/26E1 eight-orientation Skyrme stencil in the 51 metric ds^2 = -N^2 dt^2 + N^-2 (dx + beta dt)^2.
// Per site i and orientation o (weight 1/8): u = v - sum_c beta_c d_c,
//   L_o = u^T M u - (tr + B4 e4),  M = (A2 + A4 tr) I - A4 sum_a d_a d_a^T,
//   A2 = N^-4 (quadratic kinetic), A4 = N^-2 (quartic kinetic), quadratic gradient weight 1, B4 = N^2 (quartic gradient).
// With A2 = A4 = B4 = 1 and beta = 0 this is the 26E1 kernel at W = 1 (check C1). Our construction; reference model.
#include <cmath>
#include <vector>
#include <algorithm>
#ifdef _WIN32
#define EXPORT extern "C" __declspec(dllexport)
#else
#define EXPORT extern "C"
#endif
static constexpr double w = 0.125;
struct Site { double d[3][4], dv[3][4]; };

// mode 0: acceleration -> out[4N]; mode 1: densities -> dens[11N] = H, P0, P1, P2, q, e2, e4, k2, k4, Hs(beta part), unused
template <int mode>
void core(int n, double h, const double* p, const double* v, const double* A2, const double* A4, const double* B4,
          const double* A2d, const double* A4d, const double* be, const double* bed, double* out, double* dens) {
  const int NN = n * n * n, stride[3] = {n * n, n, 1};
  std::vector<double> M(mode == 0 ? 16 * NN : 0, 0.), R(mode == 0 ? 4 * NN : 0, 0.);
  if (mode == 0) std::fill(out, out + 4 * NN, 0.);
  if (mode == 1) std::fill(dens, dens + 11 * NN, 0.);
  for (int x = 0; x < n; ++x) for (int y = 0; y < n; ++y) for (int z = 0; z < n; ++z) {
    int i = (x * n + y) * n + z, coord[3] = {x, y, z};
    double ds[3][2][4] = {}, dvs[3][2][4] = {}; bool valid[3][2];
    for (int a = 0; a < 3; ++a) for (int b = 0; b < 2; ++b) {
      int s = 2 * b - 1; valid[a][b] = (coord[a] + s >= 0 && coord[a] + s < n); if (!valid[a][b]) continue; int j = i + s * stride[a];
      for (int k = 0; k < 4; ++k) { ds[a][b][k] = s * (p[4 * j + k] - p[4 * i + k]) / h; dvs[a][b][k] = s * (v[4 * j + k] - v[4 * i + k]) / h; }
    }
    const double a2 = A2[i], a4 = A4[i], b4 = B4[i], bt[3] = {be[3 * i], be[3 * i + 1], be[3 * i + 2]};
    const double a2d = mode == 0 ? A2d[i] : 0., a4d = mode == 0 ? A4d[i] : 0.;
    const double btd[3] = {mode == 0 ? bed[3 * i] : 0., mode == 0 ? bed[3 * i + 1] : 0., mode == 0 ? bed[3 * i + 2] : 0.};
    const double* vi = v + 4 * i;
    for (int o = 0; o < 8; ++o) {
      int b[3] = {o & 1, (o >> 1) & 1, (o >> 2) & 1};
      if (!valid[0][b[0]] || !valid[1][b[1]] || !valid[2][b[2]]) continue;
      const double* d[3] = {ds[0][b[0]], ds[1][b[1]], ds[2][b[2]]};
      const double* dv[3] = {dvs[0][b[0]], dvs[1][b[1]], dvs[2][b[2]]};
      double D[3][3], tr = 0., u[4], uu = 0., ud[3], Mu[4];
      for (int a = 0; a < 3; ++a) for (int c = 0; c < 3; ++c) { double t = 0.; for (int k = 0; k < 4; ++k) t += d[a][k] * d[c][k]; D[a][c] = t; }
      tr = D[0][0] + D[1][1] + D[2][2];
      for (int k = 0; k < 4; ++k) { u[k] = vi[k] - bt[0] * d[0][k] - bt[1] * d[1][k] - bt[2] * d[2][k]; uu += u[k] * u[k]; }
      for (int a = 0; a < 3; ++a) { ud[a] = 0.; for (int k = 0; k < 4; ++k) ud[a] += u[k] * d[a][k]; }
      for (int k = 0; k < 4; ++k) { Mu[k] = (a2 + a4 * tr) * u[k]; for (int a = 0; a < 3; ++a) Mu[k] -= a4 * d[a][k] * ud[a]; }
      double e4 = 0.; for (int a = 0; a < 3; ++a) for (int c = a + 1; c < 3; ++c) e4 += D[a][a] * D[c][c] - D[a][c] * D[a][c];
      if (mode == 1) {
        double vv = 0., vMv, sMs, s[4], sd[3] = {0, 0, 0}, ss = 0., vd[3] = {0, 0, 0};
        for (int k = 0; k < 4; ++k) { s[k] = vi[k] - u[k]; vv += vi[k] * vi[k]; ss += s[k] * s[k]; }
        for (int a = 0; a < 3; ++a) for (int k = 0; k < 4; ++k) { sd[a] += s[k] * d[a][k]; vd[a] += vi[k] * d[a][k]; }
        vMv = (a2 + a4 * tr) * vv; sMs = (a2 + a4 * tr) * ss; for (int a = 0; a < 3; ++a) { vMv -= a4 * vd[a] * vd[a]; sMs -= a4 * sd[a] * sd[a]; }
        double k4u = tr * uu; for (int a = 0; a < 3; ++a) k4u -= ud[a] * ud[a];
        double* Dn = dens + 11 * i;
        Dn[0] += w * (vMv - sMs + tr + b4 * e4);                      // H = u M u + U + pi.s
        for (int c = 0; c < 3; ++c) { double t = 0.; for (int k = 0; k < 4; ++k) t += Mu[k] * d[c][k]; Dn[1 + c] += -2 * w * t; }  // canonical momentum
        double N = 1. / std::sqrt(a4);                                 // A4 = N^-2
        Dn[4] += w * (4 * std::pow(N, -5) * uu + 2 * std::pow(N, -3) * k4u + 2 * N * e4);   // q = dH/dN at fixed pi (beta-order term dropped)
        Dn[5] += w * tr; Dn[6] += w * e4; Dn[7] += w * a2 * uu; Dn[8] += w * a4 * k4u; Dn[9] += w * (vMv - sMs - a2 * uu - a4 * k4u);
        continue;
      }
      // mode 0: kinetic metric, -Mdot u + M sdot, and the d-fluxes
      double sdot[4], ddv = 0., dvu[3], dsd[3], Ms[4], Mdu[4];
      for (int k = 0; k < 4; ++k) { sdot[k] = 0.; for (int c = 0; c < 3; ++c) sdot[k] += btd[c] * d[c][k] + bt[c] * dv[c][k]; }
      for (int a = 0; a < 3; ++a) { dvu[a] = 0.; dsd[a] = 0.; for (int k = 0; k < 4; ++k) { ddv += d[a][k] * dv[a][k]; dvu[a] += dv[a][k] * u[k]; dsd[a] += d[a][k] * sdot[k]; } }
      for (int k = 0; k < 4; ++k) {
        Mdu[k] = (a2d + a4d * tr + 2 * a4 * ddv) * u[k];
        Ms[k] = (a2 + a4 * tr) * sdot[k];
        for (int a = 0; a < 3; ++a) { Mdu[k] -= a4d * d[a][k] * ud[a] + a4 * (dv[a][k] * ud[a] + d[a][k] * dvu[a]); Ms[k] -= a4 * d[a][k] * dsd[a]; }
        R[4 * i + k] += w * (Ms[k] - Mdu[k]);
        for (int l = 0; l < 4; ++l) { double m = (k == l ? a2 + a4 * tr : 0.); for (int a = 0; a < 3; ++a) m -= a4 * d[a][k] * d[a][l]; M[16 * i + 4 * k + l] += w * m; }
        for (int a = 0; a < 3; ++a) {
          double g = a4 * (uu * d[a][k] - ud[a] * u[k]) - bt[a] * Mu[k] - (1 + b4 * tr) * d[a][k];
          for (int c = 0; c < 3; ++c) g += b4 * D[a][c] * d[c][k];
          int s = 2 * b[a] - 1, j = i + s * stride[a]; double flux = w * s / h * g; R[4 * i + k] -= flux; R[4 * j + k] += flux;
        }
      }
    }
  }
  if (mode == 1) return;
  for (int x = 1; x < n - 1; ++x) for (int y = 1; y < n - 1; ++y) for (int z = 1; z < n - 1; ++z) {
    int i = (x * n + y) * n + z; double L[4][4] = {}, a[4], b[4], vv = 0.;
    for (int k = 0; k < 4; ++k) { for (int l = 0; l <= k; ++l) { double t = M[16 * i + 4 * k + l]; for (int j = 0; j < l; ++j) t -= L[k][j] * L[l][j]; L[k][l] = k == l ? std::sqrt(t) : t / L[l][l]; } vv += v[4 * i + k] * v[4 * i + k]; }
    for (int k = 0; k < 4; ++k) { double t = R[4 * i + k], u = p[4 * i + k]; for (int j = 0; j < k; ++j) { t -= L[k][j] * a[j]; u -= L[k][j] * b[j]; } a[k] = t / L[k][k]; b[k] = u / L[k][k]; }
    for (int k = 3; k >= 0; --k) { for (int j = k + 1; j < 4; ++j) { a[k] -= L[j][k] * a[j]; b[k] -= L[j][k] * b[j]; } a[k] /= L[k][k]; b[k] /= L[k][k]; }
    double pa = 0., pb = 0.; for (int k = 0; k < 4; ++k) { pa += p[4 * i + k] * a[k]; pb += p[4 * i + k] * b[k]; }
    double mu = (-vv - pa) / pb; for (int k = 0; k < 4; ++k) out[4 * i + k] = a[k] + mu * b[k];
  }
}
EXPORT void accel75(int n, double h, const double* p, const double* v, const double* A2, const double* A4, const double* B4,
                        const double* A2d, const double* A4d, const double* be, const double* bed, double* out) {
  core<0>(n, h, p, v, A2, A4, B4, A2d, A4d, be, bed, out, nullptr);
}
EXPORT void dens75(int n, double h, const double* p, const double* v, const double* A2, const double* A4, const double* B4,
                       const double* be, double* dens) {
  core<1>(n, h, p, v, A2, A4, B4, nullptr, nullptr, be, nullptr, nullptr, dens);
}

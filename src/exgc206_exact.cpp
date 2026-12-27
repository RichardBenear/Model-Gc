// EX-GC206 amendment 1: exact proper cell volume and link areas on a sphere of radius R.  y = neighbours in central projection at distance 2 R tan(theta/2) (flat bisectors), f = simplices.
// Each link facet is a sum of signed right-angled tetrahedra (steps t1, t2, t3); 4^3 Gauss points; radial part of the volume in closed form.
#include <cmath>
static const double X[4] = {.06943184420297371, .33000947820757187, .6699905217924281, .9305681557970262}, W[4] = {.17392742256872692, .32607257743127307, .32607257743127307, .17392742256872692};
static double rad(double a) { if (a < 1e-2) return .25 - 5 * a / 12 + 35 * a * a / 64 - 21 * a * a * a / 32 + 385 * a * a * a * a / 512; double s = 1 + a, q = std::sqrt(s); return (-1 / q + 1 / (3 * s * q) + 2. / 3) / (a * a); }
extern "C" void exact(const double* y, int nf, const int* f, double R, double* area, double* vol) {
  *vol = 0; double R2 = R * R;
  for (int q = 0; q < nf; q++) { const int* F = f + 4 * q; int p[4]; double u[4][4], c[5][4], t[5]; for (int k = 0; k < 4; k++) c[0][k] = 0;
    auto add = [&](int k) { const double* v = y + 4 * F[p[k]]; double w[4]; for (int i = 0; i < 4; i++) w[i] = v[i];
      for (int r = 0; r < 2; r++) for (int j = 0; j < k; j++) { double a = 0; for (int i = 0; i < 4; i++) a += w[i] * u[j][i]; for (int i = 0; i < 4; i++) w[i] -= a * u[j][i]; }
      double n = 0; for (int i = 0; i < 4; i++) n += w[i] * w[i]; n = std::sqrt(n); double vv = 0, vc = 0; for (int i = 0; i < 4; i++) { u[k][i] = w[i] / n; vv += v[i] * v[i]; vc += v[i] * c[k][i]; }
      t[k] = (vv / 2 - vc) / n; for (int i = 0; i < 4; i++) c[k + 1][i] = c[k][i] + t[k] * u[k][i]; };
    for (int a = 0; a < 4; a++) { p[0] = a; add(0); double h = t[0], D2 = R2 + h * h, D = std::sqrt(D2), SA = 0, SV = 0;
      for (int b = 0; b < 4; b++) if (b != a) { p[1] = b; add(1);
        for (int e = 0; e < 4; e++) if (e != a && e != b) { p[2] = e; add(2); p[3] = 6 - a - b - e; add(3); double J = t[1] * t[2] * t[3], x1 = t[1] * t[1], x2 = t[2] * t[2], x3 = t[3] * t[3];
          for (int i = 0; i < 4; i++) for (int j = 0; j < 4; j++) for (int k = 0; k < 4; k++) { double z = X[i] * X[i] * (x1 + X[j] * X[j] * (x2 + X[k] * X[k] * x3)), w = J * W[i] * W[j] * W[k] * X[i] * X[i] * X[j], g = D2 + z; SA += w / (g * g); SV += w * rad((h * h + z) / R2); } } }
      area[F[a]] += SA * R2 * R * D; *vol += SV * h; } } }

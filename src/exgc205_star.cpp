// EX-GC205: facet volumes of the Voronoi cell of the origin.  y = neighbours (m x 4), f = simplices (nf x 4 rows of y; the origin is the fifth corner).
// mom = integral of |y|^2 over the cell.
// facet volume of link a = sum over orders (a,b,c,d) of t2 t3 t4 / 6, t_k = signed step between successive circumcentres (Gram-Schmidt).
#include <cmath>
extern "C" void facets(const double* y, int nf, const int* f, double* s, double* mom) { *mom = 0;
  for (int q = 0; q < nf; q++) { const int* F = f + 4 * q;
    int p[4]; double u[4][4], c[5][4], t[5]; for (int k = 0; k < 4; k++) c[0][k] = 0;
    auto add = [&](int k) { const double* v = y + 4 * F[p[k]]; double w[4]; for (int i = 0; i < 4; i++) w[i] = v[i];
      for (int r = 0; r < 2; r++) for (int j = 0; j < k; j++) { double a = 0; for (int i = 0; i < 4; i++) a += w[i] * u[j][i]; for (int i = 0; i < 4; i++) w[i] -= a * u[j][i]; }
      double n = 0; for (int i = 0; i < 4; i++) n += w[i] * w[i]; n = std::sqrt(n); double vv = 0, vc = 0; for (int i = 0; i < 4; i++) { u[k][i] = w[i] / n; vv += v[i] * v[i]; vc += v[i] * c[k][i]; }
      t[k] = (vv / 2 - vc) / n; for (int i = 0; i < 4; i++) c[k + 1][i] = c[k][i] + t[k] * u[k][i]; };
    for (int a = 0; a < 4; a++) { p[0] = a; add(0); double S = 0;
      for (int b = 0; b < 4; b++) if (b != a) { p[1] = b; add(1);
        for (int e = 0; e < 4; e++) if (e != a && e != b) { p[2] = e; add(2); p[3] = 6 - a - b - e; add(3); S += t[1] * t[2] * t[3];
          double z = 0, sm[4] = {0, 0, 0, 0}; for (int k = 1; k < 5; k++) for (int i = 0; i < 4; i++) { z += c[k][i] * c[k][i]; sm[i] += c[k][i]; } for (int i = 0; i < 4; i++) z += sm[i] * sm[i];
          *mom += t[0] * t[1] * t[2] * t[3] / 24 * z / 30; } }
      s[F[a]] += S / 6; } } }

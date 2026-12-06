"""EX-GC121 paper check (dev only): exact uniform-metric W on the mapped grid; shows the response engine's uniform Pi
is the second derivative along g = exp(h) (volume-preserving for traceless h). CVM, our construction.
  python src/exgc121_check.py"""
import sys, time, numpy as np
sys.path.insert(0, '/home/user/model-gc/src')
import exgc104 as X, exgc106 as Y, exgc108 as Z
def Wmap(m, L, g, a=0.9, rule='W'):
    D = 4; S = X.lat(D); N = L ** D; G = X.gexact(S, g); tot = 0.0
    for lo in range(0, N, Y.CHUNK):
        p, w = Z.mgrid(L, D, lo, min(N, lo + Y.CHUNK), a); d = X.dmat(S, p); B = Y.Bgen(rule, D, p, np.zeros(D), G)
        ev, V = np.linalg.eigh(B); Mh = V @ (np.sqrt(ev)[:, :, None] * X.adj(V)); Mmh = V @ ((1 / np.sqrt(ev))[:, :, None] * X.adj(V))
        Sg = Mh @ d @ Mmh
        tot += -(w * np.linalg.slogdet(Sg - X.adj(Sg) + m * np.eye(S['n']))[1]).sum()
    return tot / N

if __name__ == '__main__':
    from scipy.linalg import expm
    s = np.zeros((4, 4)); s[0, 1] = s[1, 0] = 1; d = np.zeros((4, 4)); d[0, 0] = 1; e = 2e-3
    for m in (0.1, 0.5):
        W0 = Wmap(m, 20, np.eye(4)); lin = 2 * (Wmap(m, 20, np.eye(4) + e * s) - W0) / e ** 2
        ex = 2 * (Wmap(m, 20, expm(e * s)) - W0) / e ** 2; wp, wm = Wmap(m, 20, np.eye(4) + e * d), Wmap(m, 20, np.eye(4) - e * d)
        print(f"m {m}: xy linear-path {lin:.6f}, exp-path {ex:.6f}, tadpole {(wp - wm) / (2 * e):.6f}, xx linear-path {(wp + wm - 2 * W0) / e ** 2:.6f}")

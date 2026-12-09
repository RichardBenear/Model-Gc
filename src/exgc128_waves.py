"""EX-GC128 Stage 1 engine: waves on a counted 2D spatial substrate with proper-rate ticks (CVM, our construction).

Sites: Poisson, one site per unit v_s of proper area (coordinate density rho0 N^(-2 gamma)). Delaunay in coordinates
(2D spatial metrics N^(-2 gamma) delta are conformally flat, so angles are proper). Count-only weights:
site v_s, triangle v_s/2, edges Whitney (angles only); P1 stiffness = cotangent weights (angles only).
Ticks: site rate N_i, edge rate sqrt(N_i N_j), triangle rate (N_i N_j N_k)^(1/3).
Lagrangian kinetic terms carry 1/rate, energy terms carry rate (H = sum over cells of rate x proper-unit rule).
Time stepping: implicit midpoint (Crank-Nicolson).
"""
import numpy as np
import scipy.sparse as sp
import scipy.sparse.linalg as sl
from scipy.spatial import Delaunay
from exgc128_geom import Complex, local_mats

BOX = (-28.0, 28.0, -16.0, 24.0)
A_LENS, S_LENS = 0.02, 4.0
K0, ENV, X0 = 2.0, 6.0, -20.0
SPONGE = 4.0
RSM = 1.0


def lapse(Y, A=A_LENS):
    r2 = Y[..., 0] ** 2 + Y[..., 1] ** 2
    return 1.0 - A * np.exp(-r2 / (2 * S_LENS ** 2))


def substrate(seed, vs, gamma, A=A_LENS, uniformN=None):
    """Common-random-number thinning of one dense Poisson set. uniformN: (N0) for the scaling gate:
    a lens-free proper set scaled by N0^gamma in coordinates."""
    rng = np.random.default_rng(seed)
    x0, x1, y0, y1 = BOX
    if uniformN is not None:
        s = uniformN ** gamma
        area = (x1 - x0) * (y1 - y0) / s ** 2
        n = rng.poisson(area / vs)
        Pp = rng.random((n, 2)) * np.array([(x1 - x0) / s, (y1 - y0) / s])
        return Pp * s + np.array([x0, y0])
    dmax = (1.0 - 0.02) ** -2  # max of N^-2gamma for gamma <= 1, A <= 0.02
    area = (x1 - x0) * (y1 - y0)
    n = rng.poisson(area / vs * dmax)
    Y = rng.random((n, 2)) * np.array([x1 - x0, y1 - y0]) + np.array([x0, y0])
    u = rng.random(n)
    keep = u < lapse(Y, A) ** (-2 * gamma) / dmax
    return Y[keep]


def vs_of(Y):
    x0, x1, y0, y1 = BOX
    return (x1 - x0) * (y1 - y0) / len(Y)


def substrate_mapped(seed, vs, gamma, A=A_LENS):
    """One proper-unit Poisson set mapped radially so its coordinate density is rho0 N^(-2 gamma):
    int_0^R N(s)^(-2 gamma) s ds = r^2/2. The same random points (hence nearly the same triangulation and the
    same scattering) serve every background; gamma = 0 or A = 0 is the identity map."""
    rng = np.random.default_rng(seed)
    x0, x1, y0, y1 = BOX
    n = rng.poisson((x1 - x0) * (y1 - y0) / vs)
    Y = rng.random((n, 2)) * np.array([x1 - x0, y1 - y0]) + np.array([x0, y0])
    if gamma == 0 or A == 0:
        return Y
    Rg = np.linspace(0, 80, 200001)
    f = lapse(np.stack([Rg, 0 * Rg], 1), A) ** (-2 * gamma) * Rg
    Fc = np.concatenate([[0], np.cumsum(0.5 * (f[1:] + f[:-1]) * np.diff(Rg))])
    r = np.hypot(Y[:, 0], Y[:, 1])
    R = np.interp(0.5 * r ** 2, Fc, Rg)
    sc = np.where(r > 0, R / np.maximum(r, 1e-300), 1.0)
    return Y * sc[:, None]


def build(Y, Nfun):
    d = Delaunay(Y)
    T = d.simplices.copy()
    P = Y[T]
    cr = (P[:, 1, 0] - P[:, 0, 0]) * (P[:, 2, 1] - P[:, 0, 1]) - (P[:, 1, 1] - P[:, 0, 1]) * (P[:, 2, 0] - P[:, 0, 0])
    bad = cr < 0
    T[bad] = T[bad][:, [0, 2, 1]]
    P = Y[T]
    # drop hull slivers (alpha shape): circumradius > 4 mean spacings; only occurs at the convex hull
    a = np.linalg.norm(P[:, 1] - P[:, 2], axis=1); bb = np.linalg.norm(P[:, 2] - P[:, 0], axis=1)
    c = np.linalg.norm(P[:, 0] - P[:, 1], axis=1)
    ar = 0.5 * np.abs((P[:, 1, 0] - P[:, 0, 0]) * (P[:, 2, 1] - P[:, 0, 1]) - (P[:, 1, 1] - P[:, 0, 1]) * (P[:, 2, 0] - P[:, 0, 0]))
    R = a * bb * c / (4 * ar + 1e-300)
    ok = R < 4.0 * np.sqrt(vs_of(Y))
    T, P = T[ok], P[ok]
    cx = Complex(Y, T, P, box=None)
    K, M, A = local_mats(P)
    Nv = Nfun(Y)
    NT = np.exp(np.log(Nv[T]).mean(1))
    NE = np.sqrt(Nv[cx.ev[:, 0]] * Nv[cx.ev[:, 1]])
    cen = P.mean(1)
    emid = 0.5 * (Y[cx.ev[:, 0]] + Y[cx.ev[:, 1]])
    return dict(cx=cx, K=K, M=M, A=A, Nv=Nv, NT=NT, NE=NE, cen=cen, emid=emid, Y=Y)


def sponge(Z, dt):
    x0, x1, y0, y1 = BOX
    dpt = np.maximum.reduce([x0 + SPONGE - Z[:, 0], Z[:, 0] - (x1 - SPONGE), y0 + SPONGE - Z[:, 1], Z[:, 1] - (y1 - SPONGE), 0 * Z[:, 0]])
    return np.exp(-2.0 * dt * (dpt / SPONGE) ** 2)


def packet(Z, b, flat_k=K0):
    """Forward (+x) packet profile: G, dG/dx at points Z."""
    dx, dy = Z[:, 0] - X0, Z[:, 1] - b
    G = np.exp(-(dx ** 2 + dy ** 2) / (2 * ENV ** 2))
    return G, -dx / ENV ** 2 * G, dx


class Run:
    """field in {'kg','mx','dk'}"""

    def __init__(self, field, geo, vs, b, dt=0.05, weights="count"):
        self.f, self.g, self.vs, self.b, self.dt = field, geo, vs, b, dt
        cx = geo["cx"]
        T = cx.T
        if weights == "count":
            w0 = np.full(cx.V, vs)              # each site one unit of proper area
            w2 = np.full(len(T), 2.0 / vs)      # each triangle half a unit
        else:
            # "smoothed count": proper area per coordinate area f = v_s / <site coordinate area> averaged over the
            # sites within RSM (a count of sites in a region = its proper area); site weight f * (its barycentric
            # coordinate area), triangle weight 1 / (f * its coordinate area). Count = volume holds at scale RSM;
            # the shapes distribute it below that scale. (weights="geomcoord" uses f = 1: no metric at all.)
            from scipy.spatial import cKDTree
            a0 = np.zeros(cx.V)
            np.add.at(a0, T.ravel(), np.repeat(geo["A"] / 3.0, 3))
            a0[a0 == 0] = vs
            if weights == "geomcoord":
                f = np.ones(cx.V)
            else:
                Y = geo["Y"]
                nb = cKDTree(Y).query_ball_point(Y, RSM)
                f = vs / np.array([a0[n].mean() for n in nb])
            fT = f[T].mean(1)
            w0 = f * a0
            w2 = 1.0 / (fT * geo["A"])
        self.w0, self.w2 = w0, w2
        if field == "kg":
            self.Mv = w0 / geo["Nv"]
            Kg, _ = cx.assemble(geo["K"], geo["M"], wT=geo["NT"])
            self.S = Kg.tocsc()
            Y = geo["Y"]
            G, Gx, dx = packet(Y, b)
            self.x = G * np.cos(K0 * dx)
            self.v = -(Gx * np.cos(K0 * dx) - K0 * G * np.sin(K0 * dx))
            Mm = sp.diags(self.Mv)
            self.lhs = sl.splu((Mm + dt * dt / 4 * self.S).tocsc())
            self.Mm = Mm
            self.damp = sponge(Y, dt)
        elif field == "mx":
            _, M1 = cx.assemble(geo["K"], geo["M"], wM=1.0 / geo["NT"])
            M2N = sp.diags(w2 * geo["NT"])
            self.S = (cx.d1.T @ M2N @ cx.d1).tocsc()
            self.Mm = M1.tocsc()
            Y = geo["Y"]
            em = geo["emid"]
            G, Gx, dx = packet(em, b)
            dyv = Y[cx.ev[:, 1], 1] - Y[cx.ev[:, 0], 1]
            ay = G * np.sin(K0 * dx) / K0
            ayx = Gx * np.sin(K0 * dx) / K0 + G * np.cos(K0 * dx)
            self.x = ay * dyv
            self.v = -ayx * dyv
            self.lhs = sl.splu((self.Mm + dt * dt / 4 * self.S).tocsc())
            self.damp = sponge(em, dt)
            self.M1N = M1
        elif field == "dk":
            V, E, F = cx.V, cx.E, len(T)
            _, M1 = cx.assemble(geo["K"], geo["M"])
            M2 = sp.diags(w2)
            H = sp.bmat([[None, cx.d0.T @ M1, None], [M1 @ cx.d0, None, cx.d1.T @ M2], [None, M2 @ cx.d1, None]])
            nh = np.sqrt(np.concatenate([geo["Nv"], geo["NE"], geo["NT"]]))
            Dn = sp.diags(nh)
            self.H = (Dn @ H @ Dn).tocsc()
            self.Mt = sp.block_diag([sp.diags(w0), M1, M2]).tocsc()
            Y = geo["Y"]
            G, Gx, dx = packet(Y, b)
            psi = np.zeros(V + E + F, complex)
            psi[:V] = G * np.exp(1j * K0 * dx)
            self.x = psi
            self.lhs = sl.splu((self.Mt + 0.5j * dt * self.H).tocsc())
            self.rhsM = (self.Mt - 0.5j * dt * self.H).tocsc()
            self.damp = np.concatenate([sponge(Y, dt), sponge(geo["emid"], dt), sponge(geo["cen"], dt)])
            self.VEF = (V, E, F)

    def step(self):
        dt = self.dt
        if self.f == "dk":
            self.x = self.lhs.solve(self.rhsM @ self.x) * self.damp
            return
        rhs = self.Mm @ self.v - dt * dt / 4 * (self.S @ self.v) - dt * (self.S @ self.x)
        v1 = self.lhs.solve(rhs)
        self.x = self.x + 0.5 * dt * (self.v + v1)
        self.v = v1
        self.x *= self.damp
        self.v *= self.damp

    def density(self):
        """Per-element weights and positions for the centroid."""
        g, cx = self.g, self.g["cx"]
        if self.f == "kg":
            kin = 0.5 * self.Mv * self.v ** 2
            uT = self.x[cx.T]
            pot = 0.5 * geo_quad(g["K"], uT) * g["NT"]
            return np.concatenate([kin, pot]), np.vstack([g["Y"], g["cen"]])
        if self.f == "mx":
            aT = self.v[cx.tri_e] * cx.tri_s
            el = 0.5 * geo_quad(g["M"], aT) / g["NT"]
            B = cx.d1 @ self.x
            mag = 0.5 * self.w2 * g["NT"] * B ** 2
            return el + mag, g["cen"]
        V, E, F = self.VEF
        p = self.x
        s0 = self.w0 * np.abs(p[:V]) ** 2
        pT = p[V:V + E][cx.tri_e] * cx.tri_s
        s1 = np.real(np.einsum('fi,fij,fj->f', np.conj(pT), g["M"], pT))
        s2 = self.w2 * np.abs(p[V + E:]) ** 2
        return np.concatenate([s0, s1, s2]), np.vstack([g["Y"], g["cen"], g["cen"]])

    def centroid(self, half=8.0, it=5):
        """Windowed energy centroid: iterate the centroid of energy within +-half of itself, starting from
        the previous centroid (or X0). Excludes energy scattered behind the packet by the random substrate."""
        w, Z = self.density()
        xc = getattr(self, "xc", X0)
        for _ in range(it):
            m = np.abs(Z[:, 0] - xc) <= half
            c = (w[m] @ Z[m]) / w[m].sum()
            xc = c[0]
        self.xc = xc
        return c, w[m].sum() / w.sum()


def geo_quad(Kloc, uT):
    return np.einsum('fi,fij,fj->f', uT, Kloc, uT)


def track(field, geo, vs, b, t_end=44.0, dt=0.05, every=0.5, weights="count"):
    r = Run(field, geo, vs, b, dt, weights)
    nst = int(round(t_end / dt))
    ev = int(round(every / dt))
    out = []
    for n in range(1, nst + 1):
        r.step()
        if n % ev == 0:
            c, w = r.centroid()
            out.append((n * dt, c[0], c[1], w))
    return np.array(out)


def angle(tr, lo=8.0, hi=18.0):
    m = (tr[:, 1] >= lo) & (tr[:, 1] <= hi)
    s = np.polyfit(tr[m, 1], tr[m, 2], 1)[0]
    return float(np.arctan(s))


def speed(tr, lo=-10.0, hi=10.0):
    m = (tr[:, 1] >= lo) & (tr[:, 1] <= hi)
    return float(np.polyfit(tr[m, 0], tr[m, 1], 1)[0])

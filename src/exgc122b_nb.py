"""EX-GC122 Stage 1b: numba 2+1 CDT engine with a marked worldline (EXPLORATORY; CVM, our construction).

Copy of the Stage 1a engine exgc122_nb.py (left unchanged), with:
  * a marked worldline wl[t] (one vertex per slice, wl[t]-wl[t+1] a timelike edge);
    geometry moves that would delete a worldline vertex ((6,2)) or a worldline edge
    ((3,2)) are rejected. No move creates a pre-existing element, so allowed moves
    stay reversible. (4,4), (2,3), (2,6) delete no vertex or timelike edge.
  * a particle move (6th move type when the worldline is on): slice s uniform, a
    same-slice neighbour w of wl[s] uniform among its deg(wl[s]) neighbours; w must be
    linked to wl[s-1] and wl[s+1]. Hastings ratio deg(v)/deg(w) e^(-Mc dX).
  * the counted coupling weight e^(-Mc X), X = sum_t n(wl[t]), n(x) = number of tets in
    slab [t, t+1] that contain x. Every move adds Mc*dX to its action change.
    Mc = M / nbar_n (spec/EX-GC122_stage1b_plan.md, coupling ii). Coupling i (length,
    e^(-M T)) is a constant and is run as Mc = 0.
  * moves take their random choices as arguments, with mode 1 = dry run returning dX
    (or INV if invalid); enum() uses this for the exact detailed-balance gate C2b.

Same ensemble and moves as the Python reference engine exgc122_cdt.py, stored as
tetrahedron-neighbour tables (tv: vertices, tn[t, i]: tet across the face opposite
vertex i). Edges and faces are not stored; validity checks search vertex stars.

Proposals here pick a tet uniformly (not a (3,1) tet or a timelike edge), so the
acceptance ratios differ from the reference engine but target the same exp(-S):
  (2,6): tet uniform, must be (3,1)                      r = N3/(N0+1) e^-dS
  (6,2): vertex uniform, in exactly 6 tets               r = N0/(N3-4) e^-dS
  (2,3): tet uniform, face uniform (pair counted twice)  r = N3/(N3+1) e^-dS
  (3,2): tet uniform, one of its 6 edges uniform; the edge must be timelike and in
         exactly 3 tets (so selection 3/(6 N3) = 1/(2 N3), as for (2,3))
                                                         r = N3/(N3-1) e^-dS
  (4,4): tet uniform, must be (3,1), base edge uniform   r = 1
"""
import math

import numpy as np
from numba import int32, int64, float64
from numba.experimental import jitclass
from numba import njit

spec = [
    ("T", int64), ("cap", int64), ("vcap", int64),
    ("tv", int32[:, :]), ("tn", int32[:, :]), ("tlo", int32[:]), ("tkind", int32[:]),
    ("tlist", int32[:]), ("tpos", int32[:]), ("tfree", int32[:]), ("ntf", int64),
    ("vtime", int32[:]), ("vtet", int32[:]), ("vlist", int32[:]), ("vpos", int32[:]),
    ("vfree", int32[:]), ("nvf", int64),
    ("N3", int64), ("N0", int64), ("n31", int64[:]),
    ("stamp", int64[:]), ("stampc", int64), ("buf", int32[:]),
    ("k0", float64), ("k3", float64), ("eps", float64), ("nbar", float64),
    ("acc", int64[:, :]),
    ("ek", int32[:, :]), ("enb", int32[:]), ("eidx", int32[:]), ("nek", int64),
    ("newt", int32[:]),
    ("wl", int32[:]), ("wlon", int64), ("Mc", float64),
    ("pbuf", int32[:]), ("pbuf2", int32[:]), ("vst", int64[:]), ("vstc", int64),
    ("tst", int64[:]), ("tstc", int64), ("lay", int32[:]),
]

INV = -9999

PAIRS = np.array([[0, 1], [0, 2], [0, 3], [1, 2], [1, 3], [2, 3]], dtype=np.int32)


@jitclass(spec)
class NB:
    def __init__(self, T, cap, vcap):
        self.T = T
        self.cap = cap
        self.vcap = vcap
        self.tv = np.full((cap, 4), -1, np.int32)
        self.tn = np.full((cap, 4), -1, np.int32)
        self.tlo = np.zeros(cap, np.int32)
        self.tkind = np.zeros(cap, np.int32)
        self.tlist = np.zeros(cap, np.int32)
        self.tpos = np.full(cap, -1, np.int32)
        self.tfree = np.arange(cap - 1, -1, -1).astype(np.int32)
        self.ntf = cap
        self.vtime = np.full(vcap, -1, np.int32)
        self.vtet = np.full(vcap, -1, np.int32)
        self.vlist = np.zeros(vcap, np.int32)
        self.vpos = np.full(vcap, -1, np.int32)
        self.vfree = np.arange(vcap - 1, -1, -1).astype(np.int32)
        self.nvf = vcap
        self.N3 = 0
        self.N0 = 0
        self.n31 = np.zeros(T, np.int64)
        self.stamp = np.zeros(cap, np.int64)
        self.stampc = 0
        self.buf = np.zeros(4096, np.int32)
        self.k0 = 0.0
        self.k3 = 0.0
        self.eps = 0.0
        self.nbar = 0.0
        self.acc = np.zeros((6, 2), np.int64)
        self.ek = np.zeros((32, 3), np.int32)
        self.enb = np.zeros(32, np.int32)
        self.eidx = np.zeros(32, np.int32)
        self.nek = 0
        self.newt = np.zeros(8, np.int32)
        self.wl = np.full(T, -1, np.int32)
        self.wlon = 0
        self.Mc = 0.0
        self.pbuf = np.zeros(512, np.int32)
        self.pbuf2 = np.zeros(512, np.int32)
        self.vst = np.zeros(vcap, np.int64)
        self.vstc = 0
        self.tst = np.zeros(cap, np.int64)
        self.tstc = 0
        self.lay = np.zeros(8192, np.int32)

    # ---------- vertices ----------
    def new_vertex(self, t):
        self.nvf -= 1
        v = self.vfree[self.nvf]
        self.vtime[v] = t
        self.vpos[v] = self.N0
        self.vlist[self.N0] = v
        self.N0 += 1
        return v

    def del_vertex(self, v):
        i = self.vpos[v]
        last = self.vlist[self.N0 - 1]
        self.vlist[i] = last
        self.vpos[last] = i
        self.N0 -= 1
        self.vpos[v] = -1
        self.vtime[v] = -1
        self.vtet[v] = -1
        self.vfree[self.nvf] = v
        self.nvf += 1

    # ---------- tets ----------
    def new_tet(self, a, b, c, d):
        self.ntf -= 1
        t = self.tfree[self.ntf]
        self.tv[t, 0] = a
        self.tv[t, 1] = b
        self.tv[t, 2] = c
        self.tv[t, 3] = d
        self.tn[t, 0] = -1
        self.tn[t, 1] = -1
        self.tn[t, 2] = -1
        self.tn[t, 3] = -1
        T = self.T
        t1 = self.vtime[a]
        t2 = t1
        for k in range(4):
            tt = self.vtime[self.tv[t, k]]
            if tt != t1:
                t2 = tt
        if (t1 + 1) % T == t2:
            lo = t1
        else:
            lo = t2
        kind = 0
        for k in range(4):
            if self.vtime[self.tv[t, k]] == lo:
                kind += 1
        self.tlo[t] = lo
        self.tkind[t] = kind
        self.tpos[t] = self.N3
        self.tlist[self.N3] = t
        self.N3 += 1
        if kind == 3:
            self.n31[lo] += 1
        for k in range(4):
            self.vtet[self.tv[t, k]] = t
        return t

    def del_tet(self, t):
        i = self.tpos[t]
        last = self.tlist[self.N3 - 1]
        self.tlist[i] = last
        self.tpos[last] = i
        self.N3 -= 1
        self.tpos[t] = -1
        if self.tkind[t] == 3:
            self.n31[self.tlo[t]] -= 1
        self.tfree[self.ntf] = t
        self.ntf += 1

    def has(self, t, v):
        return self.tv[t, 0] == v or self.tv[t, 1] == v or self.tv[t, 2] == v or self.tv[t, 3] == v

    # ---------- gluing ----------
    def collect_ext(self, old, nold):
        """Record external faces of the tets old[0:nold] (sorted keys, outside tet, its index)."""
        self.nek = 0
        for m in range(nold):
            o = old[m]
            for i in range(4):
                nb = self.tn[o, i]
                inside = False
                for m2 in range(nold):
                    if old[m2] == nb:
                        inside = True
                if inside:
                    continue
                x = np.empty(3, np.int32)
                c = 0
                for k in range(4):
                    if k != i:
                        x[c] = self.tv[o, k]
                        c += 1
                x.sort()
                j = 0
                for k in range(4):
                    if self.tn[nb, k] == o:
                        j = k
                self.ek[self.nek, 0] = x[0]
                self.ek[self.nek, 1] = x[1]
                self.ek[self.nek, 2] = x[2]
                self.enb[self.nek] = nb
                self.eidx[self.nek] = j
                self.nek += 1

    def link_new(self, nnew):
        new = self.newt
        for m in range(nnew):
            t = new[m]
            for i in range(4):
                if self.tn[t, i] != -1:
                    continue
                x = np.empty(3, np.int32)
                c = 0
                for k in range(4):
                    if k != i:
                        x[c] = self.tv[t, k]
                        c += 1
                x.sort()
                done = False
                for e in range(self.nek):
                    if self.ek[e, 0] == x[0] and self.ek[e, 1] == x[1] and self.ek[e, 2] == x[2]:
                        nb = self.enb[e]
                        self.tn[t, i] = nb
                        self.tn[nb, self.eidx[e]] = t
                        done = True
                        break
                if done:
                    continue
                for m2 in range(nnew):
                    t2 = new[m2]
                    if t2 == t:
                        continue
                    if self.has(t2, x[0]) and self.has(t2, x[1]) and self.has(t2, x[2]):
                        for k in range(4):
                            v = self.tv[t2, k]
                            if v != x[0] and v != x[1] and v != x[2]:
                                self.tn[t2, k] = t
                        self.tn[t, i] = t2
                        done = True
                        break
                if not done:
                    raise ValueError("unglued face")

    # ---------- stars ----------
    def star(self, v):
        """Tets containing v into buf[0:n]; returns n."""
        self.stampc += 1
        s = self.stampc
        t0 = self.vtet[v]
        self.buf[0] = t0
        self.stamp[t0] = s
        n = 1
        h = 0
        while h < n:
            t = self.buf[h]
            h += 1
            for i in range(4):
                if self.tv[t, i] == v:
                    continue
                nb = self.tn[t, i]
                if self.stamp[nb] != s:
                    self.stamp[nb] = s
                    self.buf[n] = nb
                    n += 1
        return n

    def edge_exists(self, p, q):
        n = self.star(p)
        for m in range(n):
            if self.has(self.buf[m], q):
                return True
        return False

    def face_exists(self, x, y, z):
        n = self.star(x)
        for m in range(n):
            t = self.buf[m]
            if self.has(t, y) and self.has(t, z):
                return True
        return False

    def dS(self, dn0, dn3):
        x0 = self.N3 - self.nbar
        x1 = x0 + dn3
        return -self.k0 * dn0 + self.k3 * dn3 + self.eps * (x1 * x1 - x0 * x0)


    # ---------- worldline helpers ----------
    def is_wl(self, x):
        return self.wlon == 1 and x >= 0 and self.wl[self.vtime[x]] == x

    def wc_t(self, t):
        """1 if existing tet t contains the worldline vertex of its lower slice."""
        lo = self.tlo[t]
        w = self.wl[lo]
        if self.has(t, w):
            return 1
        return 0

    def wc_new(self, a, b, c, d, lo):
        """Same for a tet about to be created in slab lo (a vertex id -1 = new vertex)."""
        w = self.wl[lo]
        if a == w or b == w or c == w or d == w:
            return 1
        return 0

    def snb(self, x, out):
        """Distinct same-slice neighbours of x into out; returns the count."""
        n = self.star(x)
        tt = self.vtime[x]
        c = 0
        for m in range(n):
            t = self.buf[m]
            for k in range(4):
                y = self.tv[t, k]
                if y == x or self.vtime[y] != tt:
                    continue
                dup = False
                for j in range(c):
                    if out[j] == y:
                        dup = True
                        break
                if not dup:
                    out[c] = y
                    c += 1
        return c

    def nbr_dt(self, x, dt, out):
        """Distinct neighbours of x in slice vtime[x]+dt (dt = +-1)."""
        n = self.star(x)
        tt = (self.vtime[x] + dt) % self.T
        c = 0
        for m in range(n):
            t = self.buf[m]
            for k in range(4):
                y = self.tv[t, k]
                if self.vtime[y] != tt:
                    continue
                dup = False
                for j in range(c):
                    if out[j] == y:
                        dup = True
                        break
                if not dup:
                    out[c] = y
                    c += 1
        return c

    def ncnt(self, x):
        """n(x): tets in slab [vtime(x), vtime(x)+1] containing x."""
        n = self.star(x)
        tt = self.vtime[x]
        c = 0
        for m in range(n):
            if self.tlo[self.buf[m]] == tt:
                c += 1
        return c

    def Xsum(self):
        s = 0
        for t in range(self.T):
            s += self.ncnt(self.wl[t])
        return s

    def accept(self, logr):
        if logr >= 0.0:
            return True
        return np.random.random() < math.exp(logr)

    # ---------- moves (mode 0: Monte Carlo; mode 1: dry run, returns dX or INV) ----------
    def m26(self, t, forced, tmin, tmax, mode):
        if self.tkind[t] != 3:
            return INV
        lo = self.tlo[t]
        if forced and (lo < tmin or lo > tmax):
            return INV
        if mode == 0:
            self.acc[0, 0] += 1
        iu = 0
        for k in range(4):
            if self.vtime[self.tv[t, k]] != lo:
                iu = k
        u = self.tv[t, iu]
        B = self.tn[t, iu]
        base = np.empty(3, np.int32)
        c = 0
        for k in range(4):
            if k != iu:
                base[c] = self.tv[t, k]
                c += 1
        d = -1
        for k in range(4):
            w = self.tv[B, k]
            if w != base[0] and w != base[1] and w != base[2]:
                d = w
        a, b, cc = base[0], base[1], base[2]
        dX = 0
        if self.wlon == 1:
            lom = (lo - 1) % self.T
            dX = (self.wc_new(a, b, -1, u, lo) + self.wc_new(b, cc, -1, u, lo) + self.wc_new(a, cc, -1, u, lo)
                  + self.wc_new(a, b, -1, d, lom) + self.wc_new(b, cc, -1, d, lom) + self.wc_new(a, cc, -1, d, lom)
                  - self.wc_t(t) - self.wc_t(B))
        if mode == 1:
            return dX
        if not forced:
            if not self.accept(math.log(self.N3 / (self.N0 + 1.0)) - self.dS(1, 4) - self.Mc * dX):
                return 0
        self.acc[0, 1] += 1
        old = np.empty(2, np.int32)
        old[0] = t
        old[1] = B
        self.collect_ext(old, 2)
        self.del_tet(t)
        self.del_tet(B)
        n = self.new_vertex(lo)
        self.newt[0] = self.new_tet(a, b, n, u)
        self.newt[1] = self.new_tet(b, cc, n, u)
        self.newt[2] = self.new_tet(a, cc, n, u)
        self.newt[3] = self.new_tet(a, b, n, d)
        self.newt[4] = self.new_tet(b, cc, n, d)
        self.newt[5] = self.new_tet(a, cc, n, d)
        self.link_new(6)
        return 0

    def m62(self, v, mode):
        if mode == 0:
            self.acc[1, 0] += 1
        if self.is_wl(v):
            return INV
        n = self.star(v)
        if n != 6:
            return INV
        ts = self.buf[:6].copy()
        nbv = np.empty(24, np.int32)
        c = 0
        for m in range(6):
            for k in range(4):
                w = self.tv[ts[m], k]
                if w == v:
                    continue
                dup = False
                for j in range(c):
                    if nbv[j] == w:
                        dup = True
                if not dup:
                    nbv[c] = w
                    c += 1
        if c != 5:
            return INV
        T = self.T
        t = self.vtime[v]
        sp = np.empty(5, np.int32)
        ns = 0
        u = -1
        d = -1
        nu = 0
        nd = 0
        for j in range(5):
            w = nbv[j]
            tw = self.vtime[w]
            if tw == t:
                sp[ns] = w
                ns += 1
            elif tw == (t + 1) % T:
                u = w
                nu += 1
            elif tw == (t - 1) % T:
                d = w
                nd += 1
        if ns != 3 or nu != 1 or nd != 1:
            return INV
        if self.face_exists(sp[0], sp[1], sp[2]):
            return INV
        dX = 0
        if self.wlon == 1:
            dX = self.wc_new(sp[0], sp[1], sp[2], u, t) + self.wc_new(sp[0], sp[1], sp[2], d, (t - 1) % T)
            for m in range(6):
                dX -= self.wc_t(ts[m])
        if mode == 1:
            return dX
        if not self.accept(math.log(self.N0 / (self.N3 - 4.0)) - self.dS(-1, -4) - self.Mc * dX):
            return 0
        self.acc[1, 1] += 1
        self.collect_ext(ts, 6)
        for m in range(6):
            self.del_tet(ts[m])
        self.del_vertex(v)
        self.newt[0] = self.new_tet(sp[0], sp[1], sp[2], u)
        self.newt[1] = self.new_tet(sp[0], sp[1], sp[2], d)
        self.link_new(2)
        return 0

    def m23(self, t, i, mode):
        if mode == 0:
            self.acc[2, 0] += 1
        p = self.tv[t, i]
        f = np.empty(3, np.int32)
        c = 0
        for k in range(4):
            if k != i:
                f[c] = self.tv[t, k]
                c += 1
        tf = self.vtime[f[0]]
        if self.vtime[f[1]] == tf and self.vtime[f[2]] == tf:
            return INV
        B = self.tn[t, i]
        q = -1
        for k in range(4):
            w = self.tv[B, k]
            if w != f[0] and w != f[1] and w != f[2]:
                q = w
        if self.vtime[p] == self.vtime[q]:
            return INV
        if self.edge_exists(p, q):
            return INV
        dX = 0
        if self.wlon == 1:
            lo = self.tlo[t]
            dX = (self.wc_new(p, q, f[0], f[1], lo) + self.wc_new(p, q, f[1], f[2], lo)
                  + self.wc_new(p, q, f[0], f[2], lo) - self.wc_t(t) - self.wc_t(B))
        if mode == 1:
            return dX
        if not self.accept(math.log(self.N3 / (self.N3 + 1.0)) - self.dS(0, 1) - self.Mc * dX):
            return 0
        self.acc[2, 1] += 1
        old = np.empty(2, np.int32)
        old[0] = t
        old[1] = B
        self.collect_ext(old, 2)
        self.del_tet(t)
        self.del_tet(B)
        self.newt[0] = self.new_tet(p, q, f[0], f[1])
        self.newt[1] = self.new_tet(p, q, f[1], f[2])
        self.newt[2] = self.new_tet(p, q, f[0], f[2])
        self.link_new(3)
        return 0

    def edge_tets(self, p, q, out):
        n = self.star(p)
        c = 0
        for m in range(n):
            t = self.buf[m]
            if self.has(t, q):
                if c < out.shape[0]:
                    out[c] = t
                c += 1
        return c

    def m32(self, t, j, mode):
        if mode == 0:
            self.acc[3, 0] += 1
        p = self.tv[t, PAIRS_NB[j, 0]]
        q = self.tv[t, PAIRS_NB[j, 1]]
        if self.vtime[p] == self.vtime[q]:
            return INV
        if self.is_wl(p) and self.is_wl(q):
            return INV
        ts = np.empty(3, np.int32)
        if self.edge_tets(p, q, ts) != 3:
            return INV
        oth = np.empty(12, np.int32)
        c = 0
        for m in range(3):
            for k in range(4):
                w = self.tv[ts[m], k]
                if w == p or w == q:
                    continue
                dup = False
                for jj in range(c):
                    if oth[jj] == w:
                        dup = True
                if not dup:
                    oth[c] = w
                    c += 1
        if c != 3:
            return INV
        x, y, z = oth[0], oth[1], oth[2]
        tx = self.vtime[x]
        if self.vtime[y] == tx and self.vtime[z] == tx:
            return INV
        if self.face_exists(x, y, z):
            return INV
        dX = 0
        if self.wlon == 1:
            lo = self.tlo[ts[0]]
            dX = (self.wc_new(x, y, z, p, lo) + self.wc_new(x, y, z, q, lo)
                  - self.wc_t(ts[0]) - self.wc_t(ts[1]) - self.wc_t(ts[2]))
        if mode == 1:
            return dX
        if not self.accept(math.log(self.N3 / (self.N3 - 1.0)) - self.dS(0, -1) - self.Mc * dX):
            return 0
        self.acc[3, 1] += 1
        self.collect_ext(ts, 3)
        for m in range(3):
            self.del_tet(ts[m])
        self.newt[0] = self.new_tet(x, y, z, p)
        self.newt[1] = self.new_tet(x, y, z, q)
        self.link_new(2)
        return 0

    def m44(self, t, j, mode):
        if self.tkind[t] != 3:
            return INV
        if mode == 0:
            self.acc[4, 0] += 1
        lo = self.tlo[t]
        base = np.empty(3, np.int32)
        c = 0
        for k in range(4):
            if self.vtime[self.tv[t, k]] == lo:
                base[c] = self.tv[t, k]
                c += 1
        if j == 0:
            a, b = base[0], base[1]
        elif j == 1:
            a, b = base[1], base[2]
        else:
            a, b = base[0], base[2]
        ts = np.empty(4, np.int32)
        if self.edge_tets(a, b, ts) != 4:
            return INV
        oth = np.empty(16, np.int32)
        c = 0
        for m in range(4):
            for k in range(4):
                w = self.tv[ts[m], k]
                if w == a or w == b:
                    continue
                dup = False
                for jj in range(c):
                    if oth[jj] == w:
                        dup = True
                if not dup:
                    oth[c] = w
                    c += 1
        if c != 4:
            return INV
        T = self.T
        sp = np.empty(4, np.int32)
        ns = 0
        u = -1
        w2 = -1
        nu = 0
        nd = 0
        for jj in range(4):
            w = oth[jj]
            tw = self.vtime[w]
            if tw == lo:
                sp[ns] = w
                ns += 1
            elif tw == (lo + 1) % T:
                u = w
                nu += 1
            elif tw == (lo - 1) % T:
                w2 = w
                nd += 1
        if ns != 2 or nu != 1 or nd != 1:
            return INV
        cc, d = sp[0], sp[1]
        if self.edge_exists(cc, d):
            return INV
        dX = 0
        if self.wlon == 1:
            lom = (lo - 1) % T
            dX = (self.wc_new(cc, d, a, u, lo) + self.wc_new(cc, d, b, u, lo)
                  + self.wc_new(cc, d, a, w2, lom) + self.wc_new(cc, d, b, w2, lom))
            for m in range(4):
                dX -= self.wc_t(ts[m])
        if mode == 1:
            return dX
        if dX != 0 and not self.accept(-self.Mc * dX):
            return 0
        self.acc[4, 1] += 1
        self.collect_ext(ts, 4)
        for m in range(4):
            self.del_tet(ts[m])
        self.newt[0] = self.new_tet(cc, d, a, u)
        self.newt[1] = self.new_tet(cc, d, b, u)
        self.newt[2] = self.new_tet(cc, d, a, w2)
        self.newt[3] = self.new_tet(cc, d, b, w2)
        self.link_new(4)
        return 0

    def pm_logr(self, s, k):
        """Log Metropolis-Hastings ratio of the particle move wl[s] -> k-th same-slice
        neighbour (k = -1: drawn uniformly), as used by pm; -inf if invalid. Leaves dX in pbuf[500] and w in pbuf[501].
        One star of v (neighbours, n(v)) and one star of w (links to wl[s-1], wl[s+1], n(w), deg w)."""
        T = self.T
        v = self.wl[s]
        n = self.star(v)
        dv = 0
        nv = 0
        for m in range(n):
            t = self.buf[m]
            if self.tlo[t] == s:
                nv += 1
            for kk in range(4):
                y = self.tv[t, kk]
                if y == v or self.vtime[y] != s:
                    continue
                dup = False
                for j in range(dv):
                    if self.pbuf[j] == y:
                        dup = True
                        break
                if not dup:
                    self.pbuf[dv] = y
                    dv += 1
        if k < 0:
            k = int(np.random.random() * dv)
        if k >= dv:
            return -np.inf
        w = self.pbuf[k]
        up = self.wl[(s + 1) % T]
        dn = self.wl[(s - 1) % T]
        n = self.star(w)
        fu = False
        fd = False
        nw = 0
        dw = 0
        for m in range(n):
            t = self.buf[m]
            if self.tlo[t] == s:
                nw += 1
            for kk in range(4):
                y = self.tv[t, kk]
                if y == up:
                    fu = True
                elif y == dn:
                    fd = True
                elif y != w and self.vtime[y] == s:
                    dup = False
                    for j in range(dw):
                        if self.pbuf2[j] == y:
                            dup = True
                            break
                    if not dup:
                        self.pbuf2[dw] = y
                        dw += 1
        if not (fu and fd):
            return -np.inf
        dX = nw - nv
        self.pbuf[500] = dX
        self.pbuf[501] = w
        return math.log(dv / dw) - self.Mc * dX

    def pm(self, s, k, mode):
        """Particle move: wl[s] -> its k-th same-slice neighbour (k = -1: drawn uniformly)."""
        if mode == 0:
            self.acc[5, 0] += 1
        lr = self.pm_logr(s, k)
        if lr == -np.inf:
            return INV
        if mode == 1:
            return self.pbuf[500]
        if not self.accept(lr):
            return 0
        self.acc[5, 1] += 1
        self.wl[s] = self.pbuf[501]
        return 0

    # ---------- drivers ----------
    def step(self):
        if self.wlon == 1:
            m = int(np.random.random() * 6)
        else:
            m = int(np.random.random() * 5)
        if m == 0:
            self.m26(self.tlist[int(np.random.random() * self.N3)], False, 0, 0, 0)
        elif m == 1:
            self.m62(self.vlist[int(np.random.random() * self.N0)], 0)
        elif m == 2:
            t = self.tlist[int(np.random.random() * self.N3)]
            self.m23(t, int(np.random.random() * 4), 0)
        elif m == 3:
            t = self.tlist[int(np.random.random() * self.N3)]
            self.m32(t, int(np.random.random() * 6), 0)
        elif m == 4:
            t = self.tlist[int(np.random.random() * self.N3)]
            self.m44(t, int(np.random.random() * 3), 0)
        else:
            self.pm(int(np.random.random() * self.T), -1, 0)

    def run(self, n):
        for _ in range(n):
            self.step()

    def runp(self, n):
        """Particle moves only (geometry frozen): gate C2p."""
        for _ in range(n):
            self.pm(int(np.random.random() * self.T), -1, 0)

    def run_trace(self, n, out0, out3, outx):
        for k in range(n):
            self.step()
            out0[k] = self.N0
            out3[k] = self.N3
            if self.wlon == 1 and self.Mc != 0.0:
                outx[k] = self.Xsum()

    def grow_window(self, ntarget, tmin, tmax):
        """Preparation only (not the sampled chain); worldline must be off."""
        while self.N3 < ntarget:
            m = int(np.random.random() * 4)
            if m == 0:
                self.m26(self.tlist[int(np.random.random() * self.N3)], True, tmin, tmax, 0)
            elif m == 1:
                t = self.tlist[int(np.random.random() * self.N3)]
                self.m23(t, int(np.random.random() * 4), 0)
            elif m == 2:
                t = self.tlist[int(np.random.random() * self.N3)]
                self.m32(t, int(np.random.random() * 6), 0)
            else:
                t = self.tlist[int(np.random.random() * self.N3)]
                self.m44(t, int(np.random.random() * 3), 0)

    def enum(self, cnt):
        """Exact count of valid moves from the current state, by type and dX (offset 32).
        Raw proposal counts; distinct moves = counts / (1, 1, 2, 3, 2, 1)."""
        for a in range(6):
            for b in range(65):
                cnt[a, b] = 0
        tl = self.tlist[:self.N3].copy()
        vl = self.vlist[:self.N0].copy()
        for t in tl:
            r = self.m26(t, False, 0, 0, 1)
            if r != INV:
                cnt[0, r + 32] += 1
        for v in vl:
            r = self.m62(v, 1)
            if r != INV:
                cnt[1, r + 32] += 1
        for t in tl:
            for i in range(4):
                r = self.m23(t, i, 1)
                if r != INV:
                    cnt[2, r + 32] += 1
            for j in range(6):
                r = self.m32(t, j, 1)
                if r != INV:
                    cnt[3, r + 32] += 1
            for j in range(3):
                r = self.m44(t, j, 1)
                if r != INV:
                    cnt[4, r + 32] += 1
        if self.wlon == 1:
            for s in range(self.T):
                dv = self.snb(self.wl[s], self.pbuf2)
                for k in range(dv):
                    r = self.pm(s, k, 1)
                    if r != INV:
                        cnt[5, r + 32] += 1

    # ---------- observables ----------
    def ball_counts(self, x, out):
        """Spatial triangles in slice vtime(x) touching the slice-graph ball of radius
        r-1 around x, r = 1, 2, 3 -> out[0:3]. out[0] = q(x)."""
        tt = self.vtime[x]
        self.vstc += 1
        vs = self.vstc
        self.tstc += 1
        ts = self.tstc
        self.lay[0] = x
        self.vst[x] = vs
        lo_ = 0
        hi_ = 1
        cnt = 0
        for r in range(3):
            # count (3,1) tets in slab tt touching layer r (vertices lay[lo_:hi_])
            for m in range(lo_, hi_):
                y = self.lay[m]
                n = self.star(y)
                for q in range(n):
                    t = self.buf[q]
                    if self.tkind[t] == 3 and self.tlo[t] == tt and self.tst[t] != ts:
                        self.tst[t] = ts
                        cnt += 1
            out[r] = cnt
            if r == 2:
                break
            nh = hi_
            for m in range(lo_, hi_):
                y = self.lay[m]
                c = self.snb(y, self.pbuf2)
                for j in range(c):
                    z = self.pbuf2[j]
                    if self.vst[z] != vs:
                        self.vst[z] = vs
                        self.lay[nh] = z
                        nh += 1
            lo_ = hi_
            hi_ = nh

    def meas(self, nv, A):
        """Per slice s: nv[s] = n(wl[s]); A[s, 0:3] = ball triangle counts around wl[s]."""
        out = np.zeros(3, np.int64)
        for s in range(self.T):
            x = self.wl[s]
            nv[s] = self.ncnt(x)
            self.ball_counts(x, out)
            A[s, 0] = out[0]
            A[s, 1] = out[1]
            A[s, 2] = out[2]

    def wl_ok(self):
        """Worldline integrity: alive, right slice, consecutive vertices linked."""
        bad = 0
        T = self.T
        for s in range(T):
            x = self.wl[s]
            if x < 0 or self.vpos[x] < 0 or self.vtime[x] != s:
                bad += 1
                continue
        if bad:
            return bad
        for s in range(T):
            if not self.edge_exists(self.wl[s], self.wl[(s + 1) % T]):
                bad += 1
        return bad


PAIRS_NB = PAIRS


@njit
def seed(s):
    np.random.seed(s)


def place_worldline(g, rng):
    """Put a worldline through the current triangulation: a closed chain of timelike edges,
    one vertex per slice, chosen by forward reachability from a random vertex of slice 0
    and backtracking (any valid chain is fine; particle moves then equilibrate it)."""
    import numpy as np
    T = g.T
    out = np.zeros(4096, np.int32)
    s0 = [int(v) for v in g.vlist[:g.N0] if g.vtime[v] == 0]
    rng.shuffle(s0)
    for v0 in s0:
        R = [{v0: -1}]
        for t in range(T - 1):
            nxt = {}
            for x in R[-1]:
                c = g.nbr_dt(x, 1, out)
                for y in out[:c].tolist():
                    if y not in nxt:
                        nxt[y] = x
            R.append(nxt)
        ends = []
        for x in R[-1]:
            c = g.nbr_dt(x, 1, out)
            if v0 in out[:c].tolist():
                ends.append(x)
        if not ends:
            continue
        path = [ends[int(rng.integers(len(ends)))]]
        for t in range(T - 1, 0, -1):
            path.append(R[t][path[-1]])
        path = path[::-1]
        for t, x in enumerate(path):
            g.wl[t] = x
        g.wlon = 1
        assert g.wl_ok() == 0
        return True
    return False


def build(T, cap, vcap, k0, k3, eps, nbar, s):
    """Minimal staircase start (same as the reference engine), neighbours from faces."""
    from itertools import combinations
    g = NB(T, cap, vcap)
    g.k0, g.k3, g.eps, g.nbar = float(k0), float(k3), float(eps), float(nbar)
    seed(s)
    sl = [[g.new_vertex(t) for _ in range(4)] for t in range(T)]
    tets = []
    for t in range(T):
        a = sl[t]
        b = sl[(t + 1) % T]
        for i, j, k in combinations(range(4), 3):
            tets.append((a[i], a[j], a[k], b[k]))
            tets.append((a[i], a[j], b[j], b[k]))
            tets.append((a[i], b[i], b[j], b[k]))
    ids = [g.new_tet(*vs) for vs in tets]
    faces = {}
    for tid, vs in zip(ids, tets):
        for i in range(4):
            f = tuple(sorted(vs[:i] + vs[i + 1:]))
            faces.setdefault(f, []).append((tid, i))
    tn = g.tn
    for f, l in faces.items():
        (t1, i1), (t2, i2) = l
        tn[t1, i1] = t2
        tn[t2, i2] = t1
    return g


def to_py(g):
    """Convert to a reference-engine CDT object (for C1 checks and move enumeration)."""
    import random
    from exgc122_cdt import CDT, RS
    c = CDT.__new__(CDT)
    c.T = g.T
    c.rng = random.Random(0)
    c.k0, c.k3, c.eps, c.nbar = g.k0, g.k3, g.eps, g.nbar
    c.vtime, c.vt, c.tets, c.faces, c.edges = {}, {}, {}, {}, {}
    c.allt, c.t31, c.verts, c.tl = RS(), RS(), RS(), RS()
    c.n31 = [0] * g.T
    c.ntid = 0
    c.nv = g.vcap
    c.acc = {m: [0, 0] for m in ("26", "62", "23", "32", "44")}
    for v in g.vlist[:g.N0]:
        v = int(v)
        c.vtime[v] = int(g.vtime[v])
        c.vt[v] = set()
        c.verts.add(v)
    for t in g.tlist[:g.N3]:
        c.add_tet(tuple(int(x) for x in g.tv[t]))
    return c


def check_nb(g):
    """Neighbour-table consistency: tn symmetric, shared faces match. Returns #bad."""
    bad = 0
    tv, tn = g.tv, g.tn
    for t in g.tlist[:g.N3]:
        for i in range(4):
            nb = tn[t, i]
            if nb < 0 or g.tpos[nb] < 0:
                bad += 1
                continue
            f = set(tv[t]) - {tv[t, i]}
            if not f <= set(tv[nb]):
                bad += 1
            if t not in tn[nb]:
                bad += 1
    for v in g.vlist[:g.N0]:
        if not (g.tpos[g.vtet[v]] >= 0 and v in g.tv[g.vtet[v]]):
            bad += 1
    if [int(x) for x in g.n31] != [0] * 0 and sum(g.n31) != sum(1 for t in g.tlist[:g.N3] if g.tkind[t] == 3):
        bad += 1
    return bad

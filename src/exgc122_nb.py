"""EX-GC122 Stage 1a: numba 2+1 CDT engine (EXPLORATORY; CVM, our construction).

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
]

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
        self.acc = np.zeros((5, 2), np.int64)
        self.ek = np.zeros((32, 3), np.int32)
        self.enb = np.zeros(32, np.int32)
        self.eidx = np.zeros(32, np.int32)
        self.nek = 0
        self.newt = np.zeros(8, np.int32)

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

    # ---------- moves ----------
    def m26(self, forced, tmin, tmax):
        t = self.tlist[int(np.random.random() * self.N3)]
        if self.tkind[t] != 3:
            return
        lo = self.tlo[t]
        if forced and (lo < tmin or lo > tmax):
            return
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
        if not forced:
            r = self.N3 / (self.N0 + 1.0) * math.exp(-self.dS(1, 4))
            if r < 1.0 and np.random.random() >= r:
                return
        self.acc[0, 1] += 1
        old = np.empty(2, np.int32)
        old[0] = t
        old[1] = B
        self.collect_ext(old, 2)
        self.del_tet(t)
        self.del_tet(B)
        n = self.new_vertex(lo)
        a, b, cc = base[0], base[1], base[2]
        self.newt[0] = self.new_tet(a, b, n, u)
        self.newt[1] = self.new_tet(b, cc, n, u)
        self.newt[2] = self.new_tet(a, cc, n, u)
        self.newt[3] = self.new_tet(a, b, n, d)
        self.newt[4] = self.new_tet(b, cc, n, d)
        self.newt[5] = self.new_tet(a, cc, n, d)
        self.link_new(6)

    def m62(self):
        v = self.vlist[int(np.random.random() * self.N0)]
        self.acc[1, 0] += 1
        n = self.star(v)
        if n != 6:
            return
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
            return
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
            return
        if self.face_exists(sp[0], sp[1], sp[2]):
            return
        r = self.N0 / (self.N3 - 4.0) * math.exp(-self.dS(-1, -4))
        if r < 1.0 and np.random.random() >= r:
            return
        self.acc[1, 1] += 1
        self.collect_ext(ts, 6)
        for m in range(6):
            self.del_tet(ts[m])
        self.del_vertex(v)
        self.newt[0] = self.new_tet(sp[0], sp[1], sp[2], u)
        self.newt[1] = self.new_tet(sp[0], sp[1], sp[2], d)
        self.link_new(2)

    def m23(self):
        t = self.tlist[int(np.random.random() * self.N3)]
        i = int(np.random.random() * 4)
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
            return
        B = self.tn[t, i]
        q = -1
        for k in range(4):
            w = self.tv[B, k]
            if w != f[0] and w != f[1] and w != f[2]:
                q = w
        if self.vtime[p] == self.vtime[q]:
            return
        if self.edge_exists(p, q):
            return
        r = self.N3 / (self.N3 + 1.0) * math.exp(-self.dS(0, 1))
        if r < 1.0 and np.random.random() >= r:
            return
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

    def m32(self):
        t = self.tlist[int(np.random.random() * self.N3)]
        j = int(np.random.random() * 6)
        self.acc[3, 0] += 1
        p = self.tv[t, PAIRS_NB[j, 0]]
        q = self.tv[t, PAIRS_NB[j, 1]]
        if self.vtime[p] == self.vtime[q]:
            return
        ts = np.empty(3, np.int32)
        if self.edge_tets(p, q, ts) != 3:
            return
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
            return
        x, y, z = oth[0], oth[1], oth[2]
        tx = self.vtime[x]
        if self.vtime[y] == tx and self.vtime[z] == tx:
            return
        if self.face_exists(x, y, z):
            return
        r = self.N3 / (self.N3 - 1.0) * math.exp(-self.dS(0, -1))
        if r < 1.0 and np.random.random() >= r:
            return
        self.acc[3, 1] += 1
        self.collect_ext(ts, 3)
        for m in range(3):
            self.del_tet(ts[m])
        self.newt[0] = self.new_tet(x, y, z, p)
        self.newt[1] = self.new_tet(x, y, z, q)
        self.link_new(2)

    def m44(self):
        t = self.tlist[int(np.random.random() * self.N3)]
        if self.tkind[t] != 3:
            return
        self.acc[4, 0] += 1
        lo = self.tlo[t]
        base = np.empty(3, np.int32)
        c = 0
        for k in range(4):
            if self.vtime[self.tv[t, k]] == lo:
                base[c] = self.tv[t, k]
                c += 1
        j = int(np.random.random() * 3)
        if j == 0:
            a, b = base[0], base[1]
        elif j == 1:
            a, b = base[1], base[2]
        else:
            a, b = base[0], base[2]
        ts = np.empty(4, np.int32)
        if self.edge_tets(a, b, ts) != 4:
            return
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
            return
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
            return
        cc, d = sp[0], sp[1]
        if self.edge_exists(cc, d):
            return
        self.acc[4, 1] += 1
        self.collect_ext(ts, 4)
        for m in range(4):
            self.del_tet(ts[m])
        self.newt[0] = self.new_tet(cc, d, a, u)
        self.newt[1] = self.new_tet(cc, d, b, u)
        self.newt[2] = self.new_tet(cc, d, a, w2)
        self.newt[3] = self.new_tet(cc, d, b, w2)
        self.link_new(4)

    def run(self, n):
        for _ in range(n):
            m = int(np.random.random() * 5)
            if m == 0:
                self.m26(False, 0, 0)
            elif m == 1:
                self.m62()
            elif m == 2:
                self.m23()
            elif m == 3:
                self.m32()
            else:
                self.m44()

    def run_trace(self, n, out0, out3):
        for k in range(n):
            m = int(np.random.random() * 5)
            if m == 0:
                self.m26(False, 0, 0)
            elif m == 1:
                self.m62()
            elif m == 2:
                self.m23()
            elif m == 3:
                self.m32()
            else:
                self.m44()
            out0[k] = self.N0
            out3[k] = self.N3

    def grow_window(self, ntarget, tmin, tmax):
        """Preparation only (not the sampled chain): forced (2,6) in slices tmin..tmax,
        interleaved with ordinary (2,3)/(3,2)/(4,4) moves, until N3 >= ntarget."""
        while self.N3 < ntarget:
            m = int(np.random.random() * 4)
            if m == 0:
                self.m26(True, tmin, tmax)
            elif m == 1:
                self.m23()
            elif m == 2:
                self.m32()
            else:
                self.m44()


PAIRS_NB = PAIRS


@njit
def seed(s):
    np.random.seed(s)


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

"""EX-GC122 Stage 1a: 2+1 D causal dynamical triangulations (CDT) engine.

EXPLORATORY. CVM, our construction (the engine itself is standard 2+1 CDT, after
Ambjorn-Jurkiewicz-Loll 2000-2001).

Configurations: spatial slices are triangulated 2-spheres at integer times t = 0..T-1
(periodic). Slab [t, t+1] is filled with (3,1), (2,2) and (1,3) tetrahedra (equilateral,
alpha = 1). Action S = -k0 N0 + k3 N3 + eps (N3 - Nbar)^2, weight exp(-S).

Moves: (2,6)/(6,2), (2,3)/(3,2), (4,4). Selection and acceptance (Metropolis):
  (2,6): pick a (3,1) tet uniformly (base abc at t, apex u; the (1,3) below has apex d).
         accept min(1, N31/(N0+1) e^-dS)
  (6,2): pick a vertex uniformly; it must lie in exactly 6 tets (spatial order 3).
         accept min(1, N0/(N31-2) e^-dS)
  (2,3): pick a tet and one of its 4 faces uniformly; the face must be timelike, the two
         opposite vertices p, q in different slices, edge pq absent.
         accept min(1, 2 N3/(N1t+1) e^-dS)
  (3,2): pick a timelike edge uniformly; it must lie in exactly 3 tets whose other vertices
         x, y, z span both slices, triangle xyz absent.
         accept min(1, N1t/(2 (N3-1)) e^-dS)
  (4,4): pick a (3,1) tet and one of its 3 base edges ab; ab must lie in exactly 4 tets
         (common apex above and below), edge cd absent. Flip ab -> cd. Always accepted.
"""
import math
import random
from itertools import combinations


class RS:
    """Set with O(1) add, remove and uniform random choice."""
    __slots__ = ("items", "pos")

    def __init__(self):
        self.items = []
        self.pos = {}

    def add(self, x):
        self.pos[x] = len(self.items)
        self.items.append(x)

    def remove(self, x):
        i = self.pos.pop(x)
        last = self.items.pop()
        if i < len(self.items):
            self.items[i] = last
            self.pos[last] = i

    def __len__(self):
        return len(self.items)

    def __contains__(self, x):
        return x in self.pos


FACE_OPP = ((0, 1, 2, 3), (0, 1, 3, 2), (0, 2, 3, 1), (1, 2, 3, 0))
EDGE_IDX = ((0, 1), (0, 2), (0, 3), (1, 2), (1, 3), (2, 3))


class CDT:
    def __init__(self, T, seed=0, k0=3.0, k3=0.0, eps=0.001, nbar=8000):
        assert T >= 3
        self.T = T
        self.rng = random.Random(seed)
        self.k0, self.k3, self.eps, self.nbar = k0, k3, eps, nbar
        self.vtime = {}
        self.vt = {}
        self.tets = {}
        self.faces = {}
        self.edges = {}
        self.allt = RS()
        self.t31 = RS()
        self.verts = RS()
        self.tl = RS()
        self.n31 = [0] * T
        self.ntid = 0
        self.nv = 0
        self.acc = {m: [0, 0] for m in ("26", "62", "23", "32", "44")}
        self._init_config()

    # ---------------- basic operations ----------------
    def new_vertex(self, t):
        v = self.nv
        self.nv += 1
        self.vtime[v] = t
        self.vt[v] = set()
        self.verts.add(v)
        return v

    def kind_of(self, vs):
        vt = self.vtime
        ts = [vt[v] for v in vs]
        t1 = ts[0]
        t2 = None
        for t in ts:
            if t != t1:
                t2 = t
                break
        if t2 is None:
            raise ValueError("degenerate tet")
        T = self.T
        tlow = t1 if (t1 + 1) % T == t2 else t2
        if (tlow + 1) % T not in (t1, t2) or any(t not in (t1, t2) for t in ts):
            raise ValueError("non-causal tet")
        return tlow, ts.count(tlow)

    def add_tet(self, vs):
        vs = tuple(sorted(vs))
        tlow, kind = self.kind_of(vs)
        tid = self.ntid
        self.ntid += 1
        self.tets[tid] = (vs, tlow, kind)
        faces = self.faces
        for i0, i1, i2, _ in FACE_OPP:
            f = (vs[i0], vs[i1], vs[i2])
            lst = faces.get(f)
            if lst is None:
                faces[f] = [tid]
            else:
                lst.append(tid)
        edges = self.edges
        vtime = self.vtime
        for i0, i1 in EDGE_IDX:
            e = (vs[i0], vs[i1])
            s = edges.get(e)
            if s is None:
                edges[e] = {tid}
                if vtime[e[0]] != vtime[e[1]]:
                    self.tl.add(e)
            else:
                s.add(tid)
        for v in vs:
            self.vt[v].add(tid)
        self.allt.add(tid)
        if kind == 3:
            self.t31.add(tid)
            self.n31[tlow] += 1
        return tid

    def remove_tet(self, tid):
        vs, tlow, kind = self.tets.pop(tid)
        faces = self.faces
        for i0, i1, i2, _ in FACE_OPP:
            f = (vs[i0], vs[i1], vs[i2])
            lst = faces[f]
            lst.remove(tid)
            if not lst:
                del faces[f]
        edges = self.edges
        vtime = self.vtime
        for i0, i1 in EDGE_IDX:
            e = (vs[i0], vs[i1])
            s = edges[e]
            s.discard(tid)
            if not s:
                del edges[e]
                if vtime[e[0]] != vtime[e[1]]:
                    self.tl.remove(e)
        for v in vs:
            self.vt[v].discard(tid)
        self.allt.remove(tid)
        if kind == 3:
            self.t31.remove(tid)
            self.n31[tlow] -= 1

    def _init_config(self):
        T = self.T
        sl = [[self.new_vertex(t) for _ in range(4)] for t in range(T)]
        for t in range(T):
            a = sl[t]
            b = sl[(t + 1) % T]
            for i, j, k in combinations(range(4), 3):
                self.add_tet((a[i], a[j], a[k], b[k]))
                self.add_tet((a[i], a[j], b[j], b[k]))
                self.add_tet((a[i], b[i], b[j], b[k]))

    # ---------------- action ----------------
    def dS(self, dn0, dn3):
        n3 = len(self.allt)
        x0 = n3 - self.nbar
        x1 = x0 + dn3
        return -self.k0 * dn0 + self.k3 * dn3 + self.eps * (x1 * x1 - x0 * x0)

    # ---------------- moves ----------------
    def m26(self):
        rng = self.rng
        t31 = self.t31
        tid = t31.items[int(rng.random() * len(t31))]
        vs, tlow, kind = self.tets[tid]
        vtime = self.vtime
        base = [v for v in vs if vtime[v] == tlow]
        u = [v for v in vs if vtime[v] != tlow][0]
        f = tuple(base)
        pair = self.faces[f]
        tidB = pair[0] if pair[1] == tid else pair[1]
        d = [v for v in self.tets[tidB][0] if v not in f][0]
        self.acc["26"][0] += 1
        r = len(t31) / (len(self.verts) + 1) * math.exp(-self.dS(1, 4))
        if r < 1.0 and rng.random() >= r:
            return
        self.acc["26"][1] += 1
        self.remove_tet(tid)
        self.remove_tet(tidB)
        n = self.new_vertex(tlow)
        a, b, c = f
        for x, y in ((a, b), (b, c), (a, c)):
            self.add_tet((x, y, n, u))
            self.add_tet((x, y, n, d))

    def check62(self, n):
        """Return (tids, a, b, c, u, d) if vertex n can be removed by a (6,2) move, else None."""
        ts = self.vt[n]
        if len(ts) != 6:
            return None
        nb = set()
        for tid in ts:
            nb.update(self.tets[tid][0])
        nb.discard(n)
        if len(nb) != 5:
            return None
        vtime = self.vtime
        t = vtime[n]
        T = self.T
        sp = [v for v in nb if vtime[v] == t]
        up = [v for v in nb if vtime[v] == (t + 1) % T]
        dn = [v for v in nb if vtime[v] == (t - 1) % T]
        if len(sp) != 3 or len(up) != 1 or len(dn) != 1:
            return None
        a, b, c = sorted(sp)
        if (a, b, c) in self.faces:
            return None
        return ts, a, b, c, up[0], dn[0]

    def m62(self):
        rng = self.rng
        verts = self.verts
        n = verts.items[int(rng.random() * len(verts))]
        res = self.check62(n)
        self.acc["62"][0] += 1
        if res is None:
            return
        ts, a, b, c, u, d = res
        r = len(verts) / (len(self.t31) - 2) * math.exp(-self.dS(-1, -4))
        if r < 1.0 and rng.random() >= r:
            return
        self.acc["62"][1] += 1
        for tid in list(ts):
            self.remove_tet(tid)
        del self.vt[n]
        del self.vtime[n]
        verts.remove(n)
        self.add_tet((a, b, c, u))
        self.add_tet((a, b, c, d))

    def check23(self, tid, i):
        """Face i of tet tid. Return (tidB, f, p, q) if a (2,3) move is valid, else None."""
        vs = self.tets[tid][0]
        i0, i1, i2, io = FACE_OPP[i]
        f = (vs[i0], vs[i1], vs[i2])
        vtime = self.vtime
        tf0 = vtime[f[0]]
        if vtime[f[1]] == tf0 and vtime[f[2]] == tf0:
            return None  # spatial face
        p = vs[io]
        pair = self.faces[f]
        tidB = pair[0] if pair[1] == tid else pair[1]
        vB = self.tets[tidB][0]
        q = vB[0] + vB[1] + vB[2] + vB[3] - f[0] - f[1] - f[2]
        if vtime[p] == vtime[q]:
            return None
        e = (p, q) if p < q else (q, p)
        if e in self.edges:
            return None
        return tidB, f, p, q

    def m23(self):
        rng = self.rng
        allt = self.allt
        tid = allt.items[int(rng.random() * len(allt))]
        i = int(rng.random() * 4)
        res = self.check23(tid, i)
        self.acc["23"][0] += 1
        if res is None:
            return
        tidB, f, p, q = res
        r = 2 * len(allt) / (len(self.tl) + 1) * math.exp(-self.dS(0, 1))
        if r < 1.0 and rng.random() >= r:
            return
        self.acc["23"][1] += 1
        self.remove_tet(tid)
        self.remove_tet(tidB)
        x, y, z = f
        self.add_tet((p, q, x, y))
        self.add_tet((p, q, y, z))
        self.add_tet((p, q, x, z))

    def check32(self, e):
        ts = self.edges[e]
        if len(ts) != 3:
            return None
        p, q = e
        oth = set()
        for tid in ts:
            oth.update(self.tets[tid][0])
        oth.discard(p)
        oth.discard(q)
        if len(oth) != 3:
            return None
        x, y, z = sorted(oth)
        vtime = self.vtime
        if vtime[x] == vtime[y] == vtime[z]:
            return None
        if (x, y, z) in self.faces:
            return None
        return ts, x, y, z

    def m32(self):
        rng = self.rng
        tl = self.tl
        e = tl.items[int(rng.random() * len(tl))]
        res = self.check32(e)
        self.acc["32"][0] += 1
        if res is None:
            return
        ts, x, y, z = res
        r = len(tl) / (2 * (len(self.allt) - 1)) * math.exp(-self.dS(0, -1))
        if r < 1.0 and rng.random() >= r:
            return
        self.acc["32"][1] += 1
        p, q = e
        for tid in list(ts):
            self.remove_tet(tid)
        self.add_tet((x, y, z, p))
        self.add_tet((x, y, z, q))

    def check44(self, e):
        ts = self.edges[e]
        if len(ts) != 4:
            return None
        a, b = e
        oth = set()
        for tid in ts:
            oth.update(self.tets[tid][0])
        oth.discard(a)
        oth.discard(b)
        if len(oth) != 4:
            return None
        vtime = self.vtime
        t = vtime[a]
        T = self.T
        sp = [v for v in oth if vtime[v] == t]
        up = [v for v in oth if vtime[v] == (t + 1) % T]
        dn = [v for v in oth if vtime[v] == (t - 1) % T]
        if len(sp) != 2 or len(up) != 1 or len(dn) != 1:
            return None
        c, d = sorted(sp)
        if (c, d) in self.edges:
            return None
        return ts, c, d, up[0], dn[0]

    def m44(self):
        rng = self.rng
        t31 = self.t31
        tid = t31.items[int(rng.random() * len(t31))]
        vs, tlow, kind = self.tets[tid]
        vtime = self.vtime
        base = [v for v in vs if vtime[v] == tlow]
        j = int(rng.random() * 3)
        e = (base[0], base[1]) if j == 0 else ((base[1], base[2]) if j == 1 else (base[0], base[2]))
        res = self.check44(e)
        self.acc["44"][0] += 1
        if res is None:
            return
        self.acc["44"][1] += 1
        ts, c, d, u, w = res
        a, b = e
        for t in list(ts):
            self.remove_tet(t)
        for x in (a, b):
            self.add_tet((c, d, x, u))
            self.add_tet((c, d, x, w))

    # ---------------- driver ----------------
    def run(self, nmoves):
        rng = self.rng
        ms = (self.m26, self.m62, self.m23, self.m32, self.m44)
        for _ in range(nmoves):
            ms[int(rng.random() * 5)]()

    # ---------------- observables ----------------
    @property
    def N0(self):
        return len(self.verts)

    @property
    def N3(self):
        return len(self.allt)

    def counts(self):
        return dict(N0=len(self.verts), N1=len(self.edges), N2=len(self.faces), N3=len(self.allt),
                    N31=len(self.t31), N1t=len(self.tl))


def align(prof):
    """Roll a periodic profile so its centre of volume sits at index T//2.

    Centre = circular mean of t weighted by N2(t), rounded to the nearest slice."""
    import numpy as np
    prof = np.asarray(prof, float)
    T = len(prof)
    ang = 2 * np.pi * np.arange(T) / T
    c = math.atan2((prof * np.sin(ang)).sum(), (prof * np.cos(ang)).sum())
    tc = int(round(c / (2 * np.pi) * T)) % T
    return np.roll(prof, T // 2 - tc)


# ---------------- C1: manifold checks ----------------
def check_manifold(g):
    """Full consistency and manifold check. Returns a dict of failures (empty if OK)."""
    bad = {}
    T = g.T
    # rebuild faces/edges from tets
    faces, edges = {}, {}
    for tid, (vs, tlow, kind) in g.tets.items():
        if tuple(sorted(vs)) != vs:
            bad["unsorted"] = tid
        tl2, k2 = g.kind_of(vs)
        if (tl2, k2) != (tlow, kind):
            bad["kind"] = tid
        for f in combinations(vs, 3):
            faces.setdefault(f, []).append(tid)
        for e in combinations(vs, 2):
            edges.setdefault(e, set()).add(tid)
    if set(faces) != set(g.faces) or any(sorted(faces[f]) != sorted(g.faces[f]) for f in faces):
        bad["faces_table"] = 1
    if set(edges) != set(g.edges) or any(edges[e] != g.edges[e] for e in edges):
        bad["edges_table"] = 1
    nf2 = [f for f, l in faces.items() if len(l) != 2]
    if nf2:
        bad["face_not_2"] = len(nf2)
    N0, N1, N2, N3 = len(g.verts), len(edges), len(faces), len(g.tets)
    if N2 != 2 * N3:
        bad["N2!=2N3"] = (N2, N3)
    if N0 - N1 + N2 - N3 != 0:
        bad["euler"] = N0 - N1 + N2 - N3
    used = set()
    for vs, _, _ in g.tets.values():
        used.update(vs)
    if used != set(g.verts.items) or set(g.vtime) != used:
        bad["vertex_set"] = 1
    tl = {e for e in edges if g.vtime[e[0]] != g.vtime[e[1]]}
    if tl != set(g.tl.items):
        bad["timelike_set"] = 1
    # edge links are circles
    nbad = 0
    for e, ts in edges.items():
        ts = list(ts)
        adj = {t: [] for t in ts}
        # faces containing e: each tet has exactly two
        for t in ts:
            vs = g.tets[t][0]
            for f in combinations(vs, 3):
                if e[0] in f and e[1] in f:
                    l = faces[f]
                    o = l[0] if l[1] == t else l[1]
                    adj[t].append(o)
        # 2-regular and connected
        if any(len(v) != 2 for v in adj.values()):
            nbad += 1
            continue
        seen = {ts[0]}
        stack = [ts[0]]
        while stack:
            x = stack.pop()
            for y in adj[x]:
                if y not in seen:
                    seen.add(y)
                    stack.append(y)
        if len(seen) != len(ts):
            nbad += 1
    if nbad:
        bad["edge_link"] = nbad
    # vertex links are 2-spheres (chi = 2, connected)
    nbv = 0
    for v in g.verts.items:
        tri = [tuple(x for x in g.tets[t][0] if x != v) for t in g.vt[v]]
        ve = set()
        vv = set()
        for tr in tri:
            vv.update(tr)
            ve.update(combinations(tr, 2))
        if len(vv) - len(ve) + len(tri) != 2:
            nbv += 1
    if nbv:
        bad["vertex_link"] = nbv
    # each slice a connected 2-sphere; n31 counter right
    bytime = {t: [] for t in range(T)}
    for f in faces:
        t0 = g.vtime[f[0]]
        if g.vtime[f[1]] == t0 and g.vtime[f[2]] == t0:
            bytime[t0].append(f)
    nvt = [0] * T
    for v in g.verts.items:
        nvt[g.vtime[v]] += 1
    for t in range(T):
        tri = bytime[t]
        vv = set()
        ee = set()
        for f in tri:
            vv.update(f)
            ee.update(combinations(f, 2))
        if len(vv) - len(ee) + len(tri) != 2 or nvt[t] != len(vv):
            bad.setdefault("slice", []).append(t)
        if len(tri) != g.n31[t]:
            bad.setdefault("n31", []).append(t)
        if vv:
            adj = {x: set() for x in vv}
            for a, b in ee:
                adj[a].add(b)
                adj[b].add(a)
            s0 = next(iter(vv))
            seen = {s0}
            st = [s0]
            while st:
                x = st.pop()
                for y in adj[x]:
                    if y not in seen:
                        seen.add(y)
                        st.append(y)
            if len(seen) != len(vv):
                bad.setdefault("slice_conn", []).append(t)
    if g.n31 and sum(g.n31) != len(g.t31):
        bad["t31"] = 1
    return bad


# ---------------- C2 helpers: exact enumeration of valid moves ----------------
def count_moves(g):
    """Exact number of valid moves of each kind in the current configuration
    (unordered for (2,3): each valid tet pair counted once)."""
    n26 = len(g.t31)
    n62 = sum(1 for v in g.verts.items if g.check62(v) is not None)
    n23x2 = 0
    for tid in g.allt.items:
        for i in range(4):
            if g.check23(tid, i) is not None:
                n23x2 += 1
    n32 = sum(1 for e in g.tl.items if g.check32(e) is not None)
    return n26, n62, n23x2 // 2, n32


# ---------------- preparation (initial condition only; not part of the sampled chain) ----------------
def grow_window(g, ntarget, tmin, tmax):
    """Grow from the minimal start to N3 >= ntarget, adding volume only in slices
    tmin..tmax: forced (2,6) moves on (3,1) tets based in the window, interleaved with
    ordinary (2,3)/(3,2)/(4,4) moves. This only sets the starting configuration; detailed
    balance applies from the first thermalisation sweep on."""
    rng = g.rng
    other = (g.m23, g.m32, g.m44)
    while len(g.allt) < ntarget:
        if rng.random() < 0.3:
            t31 = g.t31
            for _ in range(1000):
                tid = t31.items[int(rng.random() * len(t31))]
                vs, tlow, kind = g.tets[tid]
                if tmin <= tlow <= tmax:
                    break
            else:
                continue
            vtime = g.vtime
            f = tuple(v for v in vs if vtime[v] == tlow)
            u = [v for v in vs if vtime[v] != tlow][0]
            pair = g.faces[f]
            tidB = pair[0] if pair[1] == tid else pair[1]
            d = [v for v in g.tets[tidB][0] if v not in f][0]
            g.remove_tet(tid)
            g.remove_tet(tidB)
            n = g.new_vertex(tlow)
            a, b, c = f
            for x, y in ((a, b), (b, c), (a, c)):
                g.add_tet((x, y, n, u))
                g.add_tet((x, y, n, d))
        else:
            other[int(rng.random() * 3)]()

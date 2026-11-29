"""EX-GC70: one reciprocal interaction for the coincidence-weighted shift, with the lapse source taken from the same
Hamiltonian. Rule RL: H_beta = -sum_a Nbar_a beta_a P_a with Nbar = sqrt(N_x N_{x+a}) (the link's geometric-mean clock
rate), so the shift source dH/dbeta and the coupling carry the same weight (total weight N_x N_{x+a}, as PN2). Variant RLq
adds dH_beta/dN to the lapse source, q' = d(H_m + H_beta)/dN. 70A energy bookkeeping in a frozen non-uniform well (weighted
shift-field energy); 70B the co-moving pair. Plan: spec/EX-GC70_plan.md. EXPLORATORY. Our construction; not LaViolette's
Model G and not Chain Theory."""
import json, sys, time, platform
from pathlib import Path
import numpy as np
sys.path.insert(0, str(Path(__file__).resolve().parent))
import exgc51 as G, exgc52 as S, exgc53 as T53, exgc49 as F49, exgc66 as Q66, exgc67 as E67

ROOT = Path(__file__).resolve().parents[1]; OUT = ROOT / "results" / "EX-GC70"; Nf, shp = G.Nf, G.shp


def nbar(N):
    return np.sqrt(np.clip(Q66.Wl(N), 0, None))


def coupling(psi, N, m, B, rule):
    """(H_beta psi, source current, coupling current)."""
    P = T53.link_P(psi)
    if rule in ("RL", "RLq"):
        nb = nbar(N); return T53.Hb(psi, nb * B), nb * P, nb * P
    if rule == "P":
        return T53.Hb(psi, B), P, P
    if rule == "PN2":
        return T53.Hb(psi, B), Q66.Wl(N) * P, P
    if rule == "RPN2":
        W = Q66.Wl(N); return T53.Hb(psi, W * B), W * P, W * P
    raise ValueError(rule)


def dHb_dN(psi, N, B):
    """d<H_beta>/dN_x for RL: H_beta = -sum Nbar beta P, dNbar/dN_x = Nbar/(2N_x) on both links touching x."""
    T = nbar(N) * B * T53.link_P(psi); out = np.zeros_like(N)
    for a in range(3):
        out -= (T[a] + shp(T[a], a, -1)) / (2 * N)
    return out


def faces0(a):
    for ax in range(3):
        sl = [slice(None)] * 3; sl[ax] = 0; a[tuple(sl)] = 0; sl[ax] = -1; a[tuple(sl)] = 0
    return a


def nb_link(N, a):
    return 0.5 * (N + np.roll(N, -1, a))          # the shift-field clock factor used in 53E/55 (unchanged)


def Eb_weighted(B, gB, N, lam, kappa):
    """conserved shift-field energy of dB = Nb gB, dgB = Nb (op(Nb, B) - lam kappa j) with B fixed on the faces:
    -(sum_I gB^2 + sum_{links touching I} Nb_x Nb_y (B_y - B_x)^2) / (2 lam kappa)."""
    I = (slice(1, -1),) * 3; tot = 0.0; n = N.shape[0]
    inner = np.zeros(N.shape, bool); inner[I] = True
    for a in range(3):
        Nb = nb_link(N, a); tot += float(np.sum(gB[a][I] ** 2))
        for ax in range(3):
            sl0 = [slice(None)] * 3; sl1 = [slice(None)] * 3; sl0[ax] = slice(0, n - 1); sl1[ax] = slice(1, n); sl0, sl1 = tuple(sl0), tuple(sl1)
            touch = inner[sl0] | inner[sl1]
            tot += float(np.sum((Nb[sl0] * Nb[sl1] * (B[a][sl1] - B[a][sl0]) ** 2)[touch]))
    return -tot / (2 * lam * kappa)


def evolve(psis, ms, f, g, B, gB, kappa, lam, T, dt, rule, frozenN=False, energy=False):
    """55's RK4 with this file's coupling; RLq adds dH_beta/dN to the lapse source."""
    I = (slice(1, -1),) * 3
    def rhs(ps, f, g, B, gB):
        N = Nf(f); terms = [coupling(p, N, mm, B, rule) for p, mm in zip(ps, ms)]
        dps = [-1j * (G.Hm(p, N, mm, 0.0) + tb[0]) for p, mm, tb in zip(ps, ms, terms)]
        j = sum(tb[1] for tb in terms)
        if frozenN:
            df = np.zeros_like(f); dg = np.zeros_like(g)
        else:
            q = sum(G.charge(p, N, mm, 0.0) for p, mm in zip(ps, ms))
            if rule == "RLq":
                q = q + sum(dHb_dN(p, N, B) for p in ps)
            df = faces0(N * g); dg = np.zeros_like(g); dg[I] = N[I] * (F49.op(N, f) - kappa * q[I])
        dB = np.zeros_like(B); dgB = np.zeros_like(gB)
        for a in range(3):
            Nb = nb_link(N, a); dB[a] = faces0(Nb * gB[a]); dgB[a][I] = Nb[I] * (F49.op(Nb, B[a]) - lam * kappa * j[a][I])
        return dps, df, dg, dB, dgB
    def add(st, k, h):
        return [p + h * kp for p, kp in zip(st[0], k[0])], st[1] + h * k[1], st[2] + h * k[2], st[3] + h * k[3], st[4] + h * k[4]
    def rec(st, t):
        r = dict(t=t, Py=[S.momentum(p, 1) for p in st[0]])
        if energy:
            ps, f, g, B, gB = st; N = Nf(f); Ii = (slice(None),) + I
            Em = sum(float(np.real(np.vdot(p, G.Hm(p, N, mm, 0.0)))) for p, mm in zip(ps, ms))
            jc = sum(coupling(p, N, mm, B, rule)[2] for p, mm in zip(ps, ms)); Ei = -float(np.sum(B[Ii] * jc[Ii]))
            Eb = Eb_weighted(B, gB, N, lam, kappa); r.update(Em=Em, Ei=Ei, Eb=Eb, E=Em + Ei + Eb)
        return r
    st = (psis, f, g, B, gB); t = 0.0; hist = [rec(st, 0.0)]
    while t < T - 1e-9:
        k1 = rhs(*st); k2 = rhs(*add(st, k1, dt / 2)); k3 = rhs(*add(st, k2, dt / 2)); k4 = rhs(*add(st, k3, dt))
        st = ([p + dt / 6 * (a + 2 * b + 2 * c + d) for p, a, b, c, d in zip(st[0], k1[0], k2[0], k3[0], k4[0])],) + tuple(
            st[i] + dt / 6 * (k1[i] + 2 * k2[i] + 2 * k3[i] + k4[i]) for i in range(1, 5))
        t += dt; hist.append(rec(st, t))
    return st, hist


def init(ps, m, kap, lam, n, c, V, rule):
    f, gg, info = S.initial_field(ps, [m] * len(ps), 0.0, kap, n, c, V); N = Nf(f); z = np.zeros((3, n, n, n))
    import exgc54 as X54
    j0 = sum(coupling(p, N, m, z, rule)[1] for p in ps); B, gB = X54.initial_shift(j0, kap, lam, n, V); return f, gg, B, gB, N


def run_pair(V, rule, kscale, lam, grid="base", dt=0.1):
    g = E67.GRID[grid]; n, T = g["n"], g["T"]; p1, p2, kap, m, c = E67.setup(V, kscale, g)
    out = dict(V=V, rule=rule, kscale=kscale, lam=lam, grid=grid, dt=dt, kappa=kap, runs={})
    for lab, ps in (("pair", [p1, p2]), ("one", [p1])):
        t0 = time.time(); f, gg, B, gB, N = init(ps, m, kap, lam, n, c, V, rule)
        _, hist = evolve(ps, [m] * len(ps), f, gg, B, gB, kap, lam, T, dt, rule)
        out["runs"][lab] = dict(t=[h["t"] for h in hist], Py=[h["Py"] for h in hist], wall=time.time() - t0)
        print("70 %s V %.2f k %.3f lam %.2f %s %.0fs" % (rule, V, kscale, lam, lab, time.time() - t0), flush=True)
    t = np.array(out["runs"]["pair"]["t"]); P1 = np.array([p[0] for p in out["runs"]["pair"]["Py"]]) - np.array([p[0] for p in out["runs"]["one"]["Py"]])
    out["F1"] = float(np.polyfit(t, P1, 2)[1]); return out


def run_energy(rule, V=0.2, kscale=0.5, lam=4.0, T=8.0, dt=0.1):
    """one packet of the pair in the pair's frozen initial well (non-uniform N): drift of Em + Ei + Eb_weighted."""
    g = E67.GRID["base"]; n = g["n"]; p1, p2, kap, m, c = E67.setup(V, kscale, g)
    f, gg, info = S.initial_field([p1, p2], [m, m], 0.0, kap, n, c, V); N = Nf(f); z = np.zeros((3, n, n, n))
    import exgc54 as X54
    j0 = coupling(p1, N, m, z, rule)[1]; B, gB = X54.initial_shift(j0, kap, lam, n, V)
    _, hist = evolve([p1], [m], f, np.zeros_like(gg), B, gB, kap, lam, T, dt, rule, frozenN=True, energy=True)
    E = np.array([h["E"] for h in hist]); Ei0 = hist[0]["Ei"]
    return dict(rule=rule, hist=[{k: h[k] for k in ("t", "Em", "Ei", "Eb", "E")} for h in hist], drift=float(np.max(np.abs(E - E[0]))), Ei0=Ei0,
                drift_rel=float(np.max(np.abs(E - E[0])) / abs(Ei0)), Nmin=float(N.min()))


def part_checks():
    rng = np.random.default_rng(70); n = 13; m = 0.6; N = 1 + 0.02 * rng.standard_normal((n, n, n)); B = 1e-3 * rng.standard_normal((3, n, n, n))
    ph = rng.standard_normal((n, n, n, 4)) + 1j * rng.standard_normal((n, n, n, 4)); ps = rng.standard_normal((n, n, n, 4)) + 1j * rng.standard_normal((n, n, n, 4))
    Hph = coupling(ph, N, m, B, "RL")[0]; Hps, s, _ = coupling(ps, N, m, B, "RL")
    herm = float(abs(np.vdot(ph, Hps) - np.vdot(Hph, ps)) / abs(np.vdot(ph, Hps)))
    expect = float(abs(np.real(np.vdot(ps, Hps)) + np.sum(B * s)) / abs(np.sum(B * s)))
    # dH_beta/dN by finite differences at 5 random sites
    fd = []; an = dHb_dN(ps, N, B)
    for _ in range(5):
        x = tuple(rng.integers(1, n - 1, 3)); h = 1e-6; Np, Nm = N.copy(), N.copy(); Np[x] += h; Nm[x] -= h
        e = lambda NN: float(np.real(np.vdot(ps, coupling(ps, NN, m, B, "RL")[0])))
        fd.append(abs((e(Np) - e(Nm)) / (2 * h) - an[x]) / max(abs(an[x]), 1e-30))
    return dict(C1_herm=herm, C1_expect=expect, C2_dHdN_fd_max=max(fd))


def statics_eta(rule, V=0.2, kscale=0.5):
    """69's predictor 4/eta_q for this rule's source (one packet of the pair, its initial well, nominal preparation)."""
    g = E67.GRID["base"]; n = g["n"]; p1, p2, kap, m, c = E67.setup(V, kscale, g)
    f, gg, info = S.initial_field([p1, p2], [m, m], 0.0, kap, n, c, V); N = Nf(f); z = np.zeros((3, n, n, n))
    H = G.Hm(p1, N, m, 0.0); E = float(np.real(np.vdot(p1, H)))
    def rk(p, dt):
        k1 = -1j * G.Hm(p, N, m, 0.0); k2 = -1j * G.Hm(p + dt / 2 * k1, N, m, 0.0); k3 = -1j * G.Hm(p + dt / 2 * k2, N, m, 0.0); k4 = -1j * G.Hm(p + dt * k3, N, m, 0.0)
        return p + dt / 6 * (k1 + 2 * k2 + 2 * k3 + k4)
    xe = lambda p: float(np.sum(np.arange(n)[:, None, None] * np.real(np.sum(p.conj() * G.Hm(p, N, m, 0.0), -1))))
    vE = (xe(rk(p1, 1e-3)) - xe(rk(p1, -1e-3))) / 2e-3 / E; q = float(G.charge(p1, N, m, 0.0).sum()); j = float(coupling(p1, N, m, z, rule)[1][0].sum())
    eta = j * (1 + vE ** 2) / (q * vE); return dict(rule=rule, V=V, kscale=kscale, eta_q=eta, lam_pred=4 / eta)


JOBS = {"RLq_shal_2": (0.2, "RLq", 0.5, 4.0), "RLq_base_2": (0.2, "RLq", 1.0, 4.0), "RLq_deep_2": (0.2, "RLq", 2.0, 4.0),
        "RLq_shal_2_L426": (0.2, "RLq", 0.5, 4.26), "RLq_shal_0": (0.0, "RLq", 0.5, 4.0),
        "RL_shal_2": (0.2, "RL", 0.5, 4.0), "RL_deep_2": (0.2, "RL", 2.0, 4.0)}


if __name__ == "__main__":
    OUT.mkdir(parents=True, exist_ok=True); job = sys.argv[1]; t0 = time.time()
    if job == "checks":
        res = part_checks()
    elif job.startswith("E_"):
        res = run_energy(job[2:])
    else:
        V, rule, k, lam = JOBS[job]; res = run_pair(V, rule, k, lam)
    res["_meta"] = dict(wall_s=time.time() - t0, platform=platform.platform(), python=platform.python_version(), numpy=np.__version__)
    (OUT / f"EX-GC70_{job}.json").write_text(json.dumps(res, indent=1, default=float))

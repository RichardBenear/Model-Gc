"""EX-GC88: Wilson on-site placement test (plan spec/EX-GC88_plan.md). A: beta 3r N_x^2 (87). B: beta (r/2) sum_nn N_x N_y.
Our construction; not LaViolette's Model G and not Chain Theory.

  python src/exgc88.py
"""
import json, platform, sys, time
from pathlib import Path
import numpy as np, scipy
sys.path.insert(0, str(Path(__file__).resolve().parent))
import exgc87 as F
AL, BE, R, EPS, KS = F.AL, F.BE, F.R, F.EPS, F.KS
OUT = Path(__file__).resolve().parents[1] / 'results/EX-GC88'; OUT.mkdir(parents=True, exist_ok=True)


def Hblock(N, m, ky, kz, pres):
    L = len(N); H = np.zeros((4 * L, 4 * L), complex)
    on_t = AL[1] * np.sin(ky) + AL[2] * np.sin(kz) + BE * R * (2 - np.cos(ky) - np.cos(kz))   # transverse: same x, weight N_x^2
    link = AL[0] / 2j - BE * R / 2
    for x in range(L):
        y = (x + 1) % L; xm = (x - 1) % L; sx = slice(4 * x, 4 * x + 4); sy = slice(4 * y, 4 * y + 4)
        wx = N[x] ** 2 if pres == 'A' else 0.5 * N[x] * (N[y] + N[xm])
        H[sx, sx] += on_t * N[x] ** 2 + BE * R * wx + BE * m * N[x]
        H[sx, sy] += link * N[x] * N[y]; H[sy, sx] += link.conj().T * N[x] * N[y]
    return H


def Esea(N, m, TR, pres):
    t = 0.0
    for (ky, kz), c in TR:
        w = np.linalg.eigvalsh(Hblock(N, m, ky, kz, pres)); t += c * w[w < 0].sum()
    return t


def H3B(N, m):
    L = N.shape[0]; n = L ** 3; H = np.zeros((4 * n, 4 * n), complex); idx = lambda x, y, z: ((x % L) * L + (y % L)) * L + (z % L)
    link = [AL[i] / 2j - BE * R / 2 for i in range(3)]
    for x in range(L):
        for y in range(L):
            for z in range(L):
                s = idx(x, y, z); ss = slice(4 * s, 4 * s + 4); nn = 0.0
                for dx, dy, dz in ((1, 0, 0), (-1, 0, 0), (0, 1, 0), (0, -1, 0), (0, 0, 1), (0, 0, -1)):
                    nn += N[(x + dx) % L, (y + dy) % L, (z + dz) % L]
                H[ss, ss] += BE * (0.5 * R * N[x, y, z] * nn + m * N[x, y, z])
                for i, (dx, dy, dz) in enumerate(((1, 0, 0), (0, 1, 0), (0, 0, 1))):
                    t = idx(x + dx, y + dy, z + dz); w = N[x, y, z] * N[(x + dx) % L, (y + dy) % L, (z + dz) % L]; st = slice(4 * t, 4 * t + 4)
                    H[ss, st] += link[i] * w; H[st, ss] += link[i].conj().T * w
    return H


def Pi_fd(L, j, m, TR, E0, pres):
    c = np.cos(2 * np.pi * j * np.arange(L) / L); sd = (c ** 2).sum() * L * L; v = []
    for e in EPS:
        v.append((Esea(1 + e * c, m, TR, pres) + Esea(1 - e * c, m, TR, pres) - 2 * E0) / e ** 2 / sd)
    return (4 * v[0] - v[1]) / 3


def Pi_pert(L, j, m, TR, pres, binned=False):
    """Exact second derivative per transverse block in the flat band basis; optional binning by doubler corner."""
    x = np.arange(L); c = np.cos(2 * np.pi * j * x / L); sd = (c ** 2).sum() * L * L; e = 1e-3
    px = 2 * np.pi * x / L; tot = 0.0; bins = np.zeros(4)
    for (ky, kz), cnt in TR:
        H0 = Hblock(np.ones(L), m, ky, kz, pres); Hp = Hblock(1 + e * c, m, ky, kz, pres); Hm = Hblock(1 - e * c, m, ky, kz, pres)
        A1 = (Hp - Hm) / (2 * e); A2 = (Hp + Hm - 2 * H0) / e ** 2          # exact: H quadratic in eps
        cols = []; lam = []; corner = []
        for a in range(L):
            k = (px[a], ky, kz); h = sum(AL[i] * np.sin(k[i]) for i in range(3)) + BE * (m + R * sum(1 - np.cos(ki) for ki in k))
            ev, U = np.linalg.eigh(h); ph = np.exp(1j * px[a] * x) / np.sqrt(L)
            nd = sum(1 for ki in k if np.cos(ki) < -1e-9)          # |p_i| > pi/2 strictly; p_i = pi/2 counts as physical
            for q in range(4):
                cols.append(np.kron(ph, U[:, q])); lam.append(ev[q]); corner.append(nd)
        V = np.array(cols).T; lam = np.array(lam); corner = np.array(corner)
        a1 = V.conj().T @ A1 @ V; a2 = np.real(np.diag(V.conj().T @ A2 @ V)); sg = np.sign(lam)
        la, lb = lam[:, None], lam[None, :]
        with np.errstate(divide='ignore', invalid='ignore'):
            g = np.where(sg[:, None] * sg[None, :] < 0, 2 * np.abs(lb) / (la - lb) ** 2, 0.0)
        diag_t = sg * a2; pair = np.abs(a1) ** 2 * 2 * g
        d2 = -0.5 * (diag_t.sum() + pair.sum()); tot += cnt * d2
        if binned:
            per = -0.5 * (diag_t + 0.5 * pair.sum(1) + 0.5 * pair.sum(0))
            for b in range(4): bins[b] += cnt * per[corner == b].sum()
    out = tot / sd
    if not binned: return out
    # uniform subtraction binned by p: eps_f'' density = -2 omega''(p)/V, here per transverse multiplicity
    kk = F.kgrid(L); s2 = sum(np.sin(ki) ** 2 for ki in kk); W = sum(1 - np.cos(ki) for ki in kk)
    g_ = s2 + (m + R * W) ** 2; g1 = 4 * s2 + 2 * (m + R * W) * (m + 2 * R * W); g2 = 12 * s2 + 2 * (m + 2 * R * W) ** 2 + 4 * R * W * (m + R * W)
    w = np.sqrt(np.where(g_ > 1e-28, g_, 1)); w2 = np.where(g_ > 1e-28, g2 / (2 * w) - g1 ** 2 / (4 * w ** 3), 0)
    nd = sum((np.cos(ki) < -1e-9).astype(int) for ki in kk); sub = np.array([(-2 * w2[nd == b]).sum() / L ** 3 for b in range(4)])
    return out, (bins / sd - sub).tolist()


def ests(rows):
    kh = np.array([r['khat2'] for r in rows[:4]]); P = np.array([r['Pi_ren'] for r in rows[:4]])
    c = np.polyfit(kh[:3], P[:3], 2); A = np.vstack([kh[:3], kh[:3] ** 2]).T; b = np.linalg.lstsq(A, P[:3], rcond=None)[0]
    return dict(fit3=c[1], a=c[2], slope1=P[0] / kh[0], fit0=b[0], kh1=kh[0])


def bins_only():
    """Rerun of the doubler-share reading after fixing the corner classification at p_i = pi/2 (round-off made cos(pi/2)
    and cos(3pi/2) fall on different sides of zero, so the binned subtraction and the binned response disagreed)."""
    res = json.loads((OUT / 'EX-GC88_results.json').read_text()); old = res.get('bins'); bins = {}
    for L in (8, 16):
        TR = F.transverse(L); t, b = Pi_pert(L, 0, 0.5, TR, 'A', binned=True); bins[f'uniform_check_L{L}'] = b
    TR = F.transverse(32)
    for m in (0.2, 0.5):
        for pres in ('A', 'B'):
            tot, b = Pi_pert(32, 1, m, TR, pres, binned=True); bins[f'{pres}_m{m:g}'] = dict(total_ren=tot - F.eps_f2(32, m), bins=b, sum_bins=sum(b))
    res['bins_first_run_misclassified'] = old; res['bins'] = bins
    (OUT / 'EX-GC88_results.json').write_text(json.dumps(res, indent=1, default=float) + '\n'); print(json.dumps(bins, indent=1, default=float))


def main():
    t0 = time.process_time(); res = dict(meta=dict(platform=platform.platform(), python=sys.version.split()[0], numpy=np.__version__, scipy=scipy.__version__), KS=KS)
    TR8 = F.transverse(8); g1 = {}
    for m in (0.0, 0.5):
        num = np.sort([v for (ky, kz), c in TR8 for _ in range(c) for v in np.linalg.eigvalsh(Hblock(np.full(8, 1.1), m, ky, kz, 'B'))])
        w = F.omega(F.kgrid(8), 1.1, m).ravel(); g1[f'm{m:g}'] = float(np.abs(num - np.sort(np.concatenate([w, w, -w, -w]))).max())
    res['G1'] = g1; print('G1', g1, flush=True)
    st = {}
    for L in (16, 24, 32):
        TR = F.transverse(L)
        for m in (0.0, 0.2, 0.5):
            e2 = F.eps_f2(L, m)
            for pres in ('A', 'B'):
                E0 = Esea(np.ones(L), m, TR, pres); rows = []
                for j in range(1, L // 2 + 1):
                    P = Pi_fd(L, j, m, TR, E0, pres); rows.append(dict(j=j, khat2=4 * np.sin(np.pi * j / L) ** 2, Pi_ren=P - e2))
                es = ests(rows); st[f'{pres}_m{m:g}_L{L}'] = dict(rows=rows, **es, min_Pi_ren=min(r['Pi_ren'] for r in rows), a_rel=es['a'] / abs(e2))
                print(L, m, pres, 'K3', es['fit3'], 'slope1', es['slope1'], 'fit0', es['fit0'], 'min', st[f'{pres}_m{m:g}_L{L}']['min_Pi_ren'], flush=True)
    res['stiff'] = st
    # G3: route 2 vs route 1 at L = 16, j = 1..4; doubler bins at L = 32, j = 1
    TR = F.transverse(16); g3 = {}
    for m in (0.0, 0.2, 0.5):
        e2 = F.eps_f2(16, m)
        for pres in ('A', 'B'):
            pp = [Pi_pert(16, j, m, TR, pres) - e2 for j in (1, 2, 3, 4)]
            fd = [r['Pi_ren'] for r in st[f'{pres}_m{m:g}_L16']['rows'][:4]]
            g3[f'{pres}_m{m:g}'] = dict(pert=pp, fd=fd, maxabs=max(abs(a - b) for a, b in zip(pp, fd)))
    res['G3'] = g3; print('G3', {k: v['maxabs'] for k, v in g3.items()}, flush=True)
    TR = F.transverse(32); bins = {}
    for m in (0.2, 0.5):
        for pres in ('A', 'B'):
            tot, b = Pi_pert(32, 1, m, TR, pres, binned=True); bins[f'{pres}_m{m:g}'] = dict(total_ren=tot - F.eps_f2(32, m), bins=b, sum_bins=sum(b))
    res['bins'] = bins; print('bins', bins, flush=True)
    # C2: B in full 3D vs block, L = 8, j = 1
    c2 = {}
    for m in (0.0, 0.5):
        L = 8; TR = F.transverse(L); c = np.cos(2 * np.pi * np.arange(L) / L); sd = (c ** 2).sum() * L * L; e2 = F.eps_f2(L, m)
        E0b = Esea(np.ones(L), m, TR, 'B'); w0 = np.linalg.eigvalsh(H3B(np.ones((L, L, L)), m)); E03 = w0[w0 < 0].sum(); vb, v3 = [], []
        for e in EPS:
            vb.append((Esea(1 + e * c, m, TR, 'B') + Esea(1 - e * c, m, TR, 'B') - 2 * E0b) / e ** 2 / sd)
            s = 0
            for sgn in (1, -1):
                w = np.linalg.eigvalsh(H3B(np.broadcast_to((1 + sgn * e * c)[:, None, None], (L, L, L)).copy(), m)); s += w[w < 0].sum()
            v3.append((s - 2 * E03) / e ** 2 / sd)
        pb = (4 * vb[0] - vb[1]) / 3 - e2; p3 = (4 * v3[0] - v3[1]) / 3 - e2; c2[f'm{m:g}'] = dict(block=pb, full=p3, absdiff=abs(pb - p3))
    res['C2'] = c2; print('C2', c2, flush=True)
    # summary
    err = max(max(v['maxabs'] for v in g3.values()), max(v['absdiff'] for v in c2.values()))
    summ = {}
    for m in ('0', '0.2', '0.5'):
        for pres in ('A', 'B'):
            vals = []
            for L in (24, 32):
                s = st[f'{pres}_m{m}_L{L}']
                for nm in ('fit3', 'slope1', 'fit0'): vals.append(3 * KS[L] + s[nm])
            dk = err / st[f'{pres}_m{m}_L32']['kh1']
            lo, hi = min(vals) - dk, max(vals) + dk
            summ[f'{pres}_m{m}'] = dict(Kf32=st[f'{pres}_m{m}_L32']['fit3'], Ktot=[lo, hi], cls='positive' if lo > 0 else ('negative' if hi < 0 else 'unresolved'),
                                        min_mode=min(st[f'{pres}_m{m}_L{L}']['min_Pi_ren'] for L in (16, 24, 32)),
                                        F4=abs(st[f'{pres}_m{m}_L32']['fit3'] - st[f'{pres}_m{m}_L24']['fit3']) / abs(st[f'{pres}_m{m}_L32']['fit3']),
                                        a_rel=st[f'{pres}_m{m}_L32']['a_rel'])
        summ[f'ratio_m{m}'] = summ[f'B_m{m}']['Kf32'] / summ[f'A_m{m}']['Kf32']
    res['summary'] = summ; res['G2'] = {m: abs(summ[f'A_m{m}']['Kf32'] - v) / v for m, v in (('0.2', 0.38532885178847737), ('0.5', 0.3448187851253319))}
    res['cpu_s'] = time.process_time() - t0
    (OUT / 'EX-GC88_results.json').write_text(json.dumps(res, indent=1, default=float) + '\n')
    print(json.dumps(summ, indent=1, default=float)); print('G2', res['G2'], 'cpu', res['cpu_s'])


if __name__ == '__main__':
    bins_only() if len(sys.argv) > 1 and sys.argv[1] == 'bins' else main()

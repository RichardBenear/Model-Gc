"""EX-GC174X gates G1-G4 (cloud, small boxes).  CVM, our construction.   python src/exgc174x_gates.py
G1 flat identity ||D^dag D - P_B x I|| on one C32 block (a = 1/4 masses).
G2 frame gauge: random local SO(4) frame per site (edge directions rotated, transports dressed) leaves P_B unchanged.
G3 cloud fermion ln det of one C32 block vs the EX-GC158 PC record.
G4 uniform strain with an n = 4 internal ring (t = 0.5; fermion antiperiodic k = (2j+1)pi/4, twisted mass
   i t sin k gamma5 V, Wilson ring mass t(1 - cos k); bosons periodic k = 2 j pi/4): signed Pi_uni equals the
   twist-only number built from bosons alone (sum over antiperiodic minus periodic k of 2 ln det P_B(k))."""
import os
for _k in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS"): os.environ[_k] = "1"
import sys, json, time, pickle
from pathlib import Path
ROOT = Path(__file__).resolve().parents[1]; sys.path.insert(0, str(ROOT / 'src'))
import numpy as np
from scipy.stats import special_ortho_group
import exgc155 as R, exgc155_run as X, exgc158_run as G8, exgc174x as Z, exgc174x_run as RX
out = {}; t0 = time.process_time()
# G1, G3 on C32
L, Lt, ms, nch = G8.CONF['C32']; RX.combi(L); Xp, cb = pickle.loads(RX.combi_path(L).read_bytes())
g = R.F.Geo(cb, Xp, X.mets(L)['flat'](0.0)); th, w = G8.blocks(Lt)[0]; R.set_bloch(g, th)
D = Z.fermion(g, ms[0]); P, DD = Z.boson(g, ms[0]); Dt = (D.conj().T @ D).tocsr()
out['G1_flat_identity'] = Z.offtrace(Dt, P)
rec = json.loads((ROOT / 'results/EX-GC158/records/C32_flat_c0.json').read_text())
ref = rec['block_logdet'][str(round(ms[0], 6))][0]; mine = Z.logdet(D)
out['G3_fermion_vs_GC158'] = dict(cloud=mine, pc=ref, rel=abs(mine - ref) / abs(ref))
# G2 frame gauge on a ripple build (cos1, eps 0.05) of the L = 8 dev box
L8 = 8; X8 = R.supercell(L8); cb8 = R.F.Combi(X8, X.mets(L8)['flat'](0.0), np.array([4., 4., float(L8), 4.]))
g8 = R.F.Geo(cb8, X8, X.mets(L8)['cos1'](0.05)); R.set_bloch(g8, R.thetas(8)[1]); P1, _ = Z.boson(g8, 0.3)
rng = np.random.default_rng(1742026); O = special_ortho_group.rvs(4, size=g8.N, random_state=rng)
ni, nj = g8.ni.copy(), g8.nj.copy()
g8.ni = np.einsum('eab,eb->ea', O[g8.i], ni); g8.nj = np.einsum('eab,eb->ea', O[g8.j], nj)
P2, _ = Z.boson(g8, 0.3); g8.ni, g8.nj = ni, nj
out['G2_frame_gauge'] = float(abs(P2 - P1).max() / abs(P1).max())
# G4 uniform strain with the ring, L = 8 box, one Bloch block (Lt = 4), m = 0.3 lattice units
t = 0.5; n = 4; DLu = 0.01; kF = [(2 * j + 1) * np.pi / n for j in range(n)]; kB = [2 * j * np.pi / n for j in range(n)]
def S(e):
    gu = R.F.Geo(cb8, X8, X.mets(L8)['uni' if e else 'flat'](e)); R.set_bloch(gu, R.thetas(4)[0]); f = b = bt = 0.0
    for k in kF:
        Mk, mu = 0.3 + t * (1 - np.cos(k)), t * np.sin(k)
        f += Z.logdet(Z.fermion(gu, Mk, mu)); bt += 2 * Z.logdet(Z.boson(gu, Mk, mu)[0])
    for k in kB:
        Mk, mu = 0.3 + t * (1 - np.cos(k)), t * np.sin(k); b += 2 * Z.logdet(Z.boson(gu, Mk, mu)[0])
    return f - b, bt - b, f - bt
v = {e: S(e) for e in (0.0, DLu, -DLu)}
Pi = [(v[DLu][q] + v[-DLu][q] - 2 * v[0.0][q]) / DLu ** 2 for q in range(3)]
out['G4_uniform_ring'] = dict(signed=Pi[0], twist_only=Pi[1], fermion_minus_2boson_same_k=Pi[2], rel=abs(Pi[0] - Pi[1]) / abs(Pi[1]))
out['cpu_s'] = time.process_time() - t0; out['meta'] = X.META()
(ROOT / 'results/EX-GC174X/gates.json').write_text(json.dumps(out, indent=1) + '\n'); print(json.dumps(out, indent=1))

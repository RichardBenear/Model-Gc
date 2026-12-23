"""EX-GC174Y gates H1-H4 on one C32 block (cloud).  CVM, our construction.   python src/exgc174y_gates.py"""
import os
for _k in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS"): os.environ[_k] = "1"
import sys, json, time, pickle
from pathlib import Path
ROOT = Path(__file__).resolve().parents[1]; sys.path.insert(0, str(ROOT / 'src'))
import numpy as np
import exgc155 as R, exgc155_run as X, exgc158_run as G8, exgc174x as Z, exgc174x_run as RX, exgc137b as B
t0 = time.process_time(); out = {}; L = 32; RX.combi(L); Xp, cb = pickle.loads(RX.combi_path(L).read_bytes())
th = G8.blocks(8)[0][0]; m = 0.3 * 0.25; T = 0.5
g = R.F.Geo(cb, Xp, X.mets(L)['cos1'](X.DL)); R.set_bloch(g, th)
k = np.pi / 4; a = Z.logdet(Z.fermion(g, m + T * (1 - np.cos(k)), T * np.sin(k))); b = Z.logdet(Z.fermion(g, m + T * (1 - np.cos(k)), -T * np.sin(k)))
out['H1_ring_symmetry'] = abs(a - b) / abs(a)
g0 = R.F.Geo(cb, Xp, X.mets(L)['flat'](0.0)); R.set_bloch(g0, th)
met = B.Metric('gaugez', eps=0.05, n=1, L=float(L), d=4); gz = R.F.Geo(cb, met.remap(Xp), met); R.set_bloch(gz, th)
f0, fz = Z.logdet(Z.fermion(g0, m)), Z.logdet(Z.fermion(gz, m)); b0, bz = Z.logdet(Z.boson(g0, m)[0]), Z.logdet(Z.boson(gz, m)[0])
out['H2_coordinate_invariance'] = dict(fermion=abs(fz - f0) / abs(f0), boson=abs(bz - b0) / abs(b0), nrisky=int(gz.nrisky))
out['H3_identity'] = {}
for r in (0.5, 1.5):
    D = Z.fermion(g0, m, r=r); P = Z.boson(g0, m, r=r)[0]; out['H3_identity'][str(r)] = Z.offtrace((D.conj().T @ D).tocsr(), P)
rec = json.loads((ROOT / 'results/EX-GC174X/records/C32_cos1_c0.json').read_text())
ref = rec['block_logdet']['B0'][str(round(m, 6))][0]; mine = Z.logdet(Z.boson(g, m, 0.0)[0])
out['H4_k0_boson_vs_174X'] = dict(cloud=mine, pc=ref, rel=abs(mine - ref) / abs(ref))
out['cpu_s'] = time.process_time() - t0; out['meta'] = X.META()
(ROOT / 'results/EX-GC174Y/gates.json').write_text(json.dumps(out, indent=1) + '\n'); print(json.dumps(out, indent=1))

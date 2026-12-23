"""EX-GC174Y production driver (construction B regular points, EX-GC158 boxes C32 and F64, transverse physical 2).
Three parts, masses +-0.3 and +-1.2 physical (lattice m a), eps 0.01 with the EX-GC158 translate trick:
  ring: internal n = 4 ring, t = 0.5 (lattice units).  Fermion modes k = pi/4, 3pi/4 (each weight 2: k and 2pi - k
        give the same |det|), D = D_W(m + t(1 - cos k)) + i t sin k gamma5 V.  Boson modes k = pi/2 (weight 2) and pi;
        k = 0 is the no-ring boson already in the EX-GC174X records.  P = P_B(m + t(1 - cos k)) + (t sin k)^2 V^2.
        Builds flat, cos1, cos2.
  conf: conformal ripple conf1 (volume-preserving, points remapped to density sqrt g), n = 1, 2; flat from EX-GC158/174X.
        Fermion and B0 boson, no ring.
  wils: Wilson strength r = 0.5 and 1.5 (fermion and B0 boson with the same r), builds flat, cos1, cos2, no ring.
Plan spec/EX-GC174Y_plan.md.  CVM, our construction.
    PowerShell:  $env:MODELG_WORKERS=8; python src/exgc174y_run.py run       (resumable per task)
                 python src/exgc174y_run.py cost C32 ring cos1              (timing, not recorded)"""
import os
for _k in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS"): os.environ[_k] = "1"
import sys, json, time, pickle, math
from multiprocessing import Pool
from pathlib import Path
ROOT = Path(__file__).resolve().parents[1]; sys.path.insert(0, str(ROOT / 'src'))
import numpy as np
import exgc155_run as X, exgc158_run as G8, exgc174x_run as RX
OUT = Path(os.environ.get('GC174Y_OUT', ROOT / 'results/EX-GC174Y')); STOP_H = float(os.environ.get('GC174Y_STOP_H', 7.5))
NW = int(os.environ.get('MODELG_WORKERS', 2)); DL = X.DL; T = 0.5; PHYS = [0.3, 1.2]
BOX = {'C32': (32, 8, 0.25, 1), 'F64': (64, 16, 0.125, 4)}          # L, Lt, a, chunks
PARTS = {'ring': [('flat', 0.0), ('cos1', DL), ('cos2', DL)], 'conf': [('conf1_1', DL), ('conf1_2', DL)],
         'wils05': [('flat', 0.0), ('cos1', DL), ('cos2', DL)], 'wils15': [('flat', 0.0), ('cos1', DL), ('cos2', DL)]}
KF = [(np.pi / 4, 2.0), (3 * np.pi / 4, 2.0)]; KB = [(np.pi / 2, 2.0), (np.pi, 1.0)]


def tasks():
    out = []
    for box in ('C32', 'F64'):
        for part in ('ring', 'conf', 'wils05', 'wils15'):
            for ch, e in PARTS[part]:
                for k in range(BOX[box][3]): out.append((box, part, ch, e, k))
    return out


def rec_path(a): return OUT / 'records' / f'{a[0]}_{a[1]}_{a[2]}_c{a[4]}.json'


def used_h():
    f = OUT / 'ledger.jsonl'
    return sum(json.loads(l)['cpu_s'] for l in f.read_text().splitlines() if l.strip()) / 3600 if f.exists() else 0.0


def geometry(box, ch, e):
    import exgc155 as R, exgc137b as B
    L = BOX[box][0]; Xp, cb = pickle.loads(RX.combi_path(L).read_bytes())
    if ch.startswith('conf1'):
        met = B.Metric('conf1', eps=e, n=int(ch[-1]), L=float(L), d=4); return R, R.F.Geo(cb, met.remap(Xp), met)
    return R, R.F.Geo(cb, Xp, X.mets(L)[ch](e))


def block_values(Z, g, part, M):
    v = {}
    if part == 'ring':
        for k, w in KF: v[f'F{k:.4f}'] = Z.logdet(Z.fermion(g, M + T * (1 - np.cos(k)), T * np.sin(k)))
        for k, w in KB: v[f'B{k:.4f}'] = Z.logdet(Z.boson(g, M + T * (1 - np.cos(k)), T * np.sin(k))[0])
    else:
        r = {'conf': 1.0, 'wils05': 0.5, 'wils15': 1.5}[part]
        v['F'] = Z.logdet(Z.fermion(g, M, r=r)); v['B0'] = Z.logdet(Z.boson(g, M, r=r)[0])
    return v


def task(a, record=True):
    box, part, ch, e, k = a; t0 = time.process_time()
    try:
        if record and used_h() >= STOP_H: return dict(task=list(a), error='in-run stop reached', cpu_s=0.0)
        import exgc174x as Z
        L, Lt, aa, nch = BOX[box]; R, g = geometry(box, ch, e); bl = G8.blocks(Lt)[k::nch]; per = {}
        for mp in PHYS:
            for s in (1, -1):
                key = str(round(s * mp, 6)); rows = []
                for th, w in bl: R.set_bloch(g, th); rows.append(block_values(Z, g, part, s * mp * aa))
                per[key] = {q: [r_[q] for r_ in rows] for q in rows[0]}
        tot = {m: {q: math.fsum(w * x for (_, w), x in zip(bl, v)) for q, v in d.items()} for m, d in per.items()}
        r = dict(task=list(a), L=L, Lt=Lt, a=aa, t=T, ring_F=KF, ring_B=KB, logdet=tot, block_logdet=per,
                 block_weight=[w for _, w in bl], thetas=[list(th) for th, _ in bl], nrisky=int(g.nrisky),
                 cpu_s=time.process_time() - t0, meta=X.META())
        if record: p = rec_path(a); p.parent.mkdir(parents=True, exist_ok=True); p.write_text(json.dumps(r) + '\n')
        return r
    except Exception as ex:
        import traceback; traceback.print_exc(); return dict(task=list(a), error=repr(ex), cpu_s=time.process_time() - t0)


def log(r):
    with open(OUT / 'ledger.jsonl', 'a') as f:
        f.write(json.dumps(dict(task=r['task'], cpu_s=r['cpu_s'], error=r.get('error', ''), time=time.strftime('%Y-%m-%d %H:%M:%S'))) + '\n')
    print(r['task'], r.get('error', 'ok'), 'cpu %.3f h' % (r['cpu_s'] / 3600), 'total %.2f h' % used_h(), flush=True)


if __name__ == '__main__':
    mode = sys.argv[1]
    if mode == 'cost':
        box, part, ch = sys.argv[2:5]; RX.combi(BOX[box][0]); e = dict(PARTS[part])[ch]
        r = task((box, part, ch, e, 0), record=False); print('task cpu s', r['cpu_s'], r.get('error', ''), 'blocks', len(r.get('block_weight', [])))
        sys.exit()
    if mode == 'run':
        OUT.mkdir(parents=True, exist_ok=True)
        for box in ('C32', 'F64'):
            c = RX.combi(BOX[box][0])
            if c: log(dict(task=['combi', BOX[box][0]], cpu_s=c))
            todo = [t for t in tasks() if t[0] == box and not rec_path(t).exists()]
            if used_h() >= STOP_H: print('stop reached'); break
            with Pool(NW) as pool:
                for r in pool.imap_unordered(task, todo): log(r)

"""EX-GC174X production driver: boson ln det on exactly the EX-GC158 builds and Bloch blocks, so the committed
EX-GC158 fermion records (block by block) supply ln|det D| and only the bosons are new.
Boson (main, 'B0'): P_B = 1/4 tr_spin(D0^dag D0), D0 = construction-B operator with spin transport U -> 1.
Alternative ('BS', diagnostic, F64 only): P_S = 1/4 tr_spin(D^dag D) with the true U (the "spin-traced square").
Signed action per configuration: S = ln|det D| - 2 ln det P   (4 real scalars per Dirac field; no PV).
Tasks (name, build, chunk) as EX-GC158; masses +m and -m; same eps = 0.01, translate trick of EX-GC158.
Plan spec/EX-GC174X_plan.md (pre-run spec section).  CVM, our construction.
    PowerShell:  $env:MODELG_WORKERS=8; python src/exgc174x_run.py run      (resumable per task)
                 python src/exgc174x_run.py cost C32 flat                       (one-task timing, not recorded)"""
import os
for _k in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS"): os.environ[_k] = "1"
import sys, json, time, pickle, math
from multiprocessing import Pool
from pathlib import Path
ROOT = Path(__file__).resolve().parents[1]; sys.path.insert(0, str(ROOT / 'src'))
import numpy as np
import exgc155_run as X, exgc158_run as G8
OUT = Path(os.environ.get('GC174X_OUT', ROOT / 'results/EX-GC174X')); STOP_H = float(os.environ.get('GC174X_STOP_H', 9.5))
NW = int(os.environ.get('MODELG_WORKERS', 2))
ORDER = ['C32', 'F64', 'F128', 'F256']
KINDS = {'C32': ['B0', 'BS'], 'F64': ['B0', 'BS'], 'F128': ['B0'], 'F256': ['B0']}


def tasks():
    T = []
    for name in ORDER:
        L, Lt, ms, nch = G8.CONF[name]
        for ch, e in G8.BUILDS:
            for k in range(nch): T.append((name, ch, e, k))
    return T


def rec_path(name, ch, k): return OUT / 'records' / f'{name}_{ch}_c{k}.json'


def used_h():
    f = OUT / 'ledger.jsonl'
    return sum(json.loads(l)['cpu_s'] for l in f.read_text().splitlines() if l.strip()) / 3600 if f.exists() else 0.0


def combi_path(L): return OUT / 'partial' / f'combi_L{L}.pkl'


def combi(L):
    import exgc155 as R
    p = combi_path(L)
    if p.exists(): return 0.0
    p.parent.mkdir(parents=True, exist_ok=True)
    for q in [G8.combi_path(L)] + [ROOT / 'results' / s for s in G8.REUSE.get(L, [])]:
        if Path(q).exists(): p.write_bytes(Path(q).read_bytes()); return 0.0
    t0 = time.process_time(); Xp = R.supercell(L); cb = R.F.Combi(Xp, X.mets(L)['flat'](0.0), np.array([4., 4., float(L), 4.]))
    tmp = p.with_suffix('.tmp'); tmp.write_bytes(pickle.dumps((Xp, cb))); tmp.replace(p); return time.process_time() - t0


def bos_logdets(g, m, kinds):
    import exgc174x as Z, scipy.sparse as sp
    out = {}
    if 'B0' in kinds: P, _ = Z.boson(g, m); out['B0'] = Z.logdet(P)
    if 'BS' in kinds:
        D = Z.fermion(g, m); DD = (D.conj().T @ D).tocsr(); P = sum(DD[a::4, a::4] for a in range(4)) / 4.0
        out['BS'] = Z.logdet(P.tocsc())
    return out


def task(a, record=True):
    name, ch, e, k = a; t0 = time.process_time()
    try:
        if record and used_h() >= STOP_H: return dict(task=list(a), error='in-run stop reached', cpu_s=0.0)
        import exgc155 as R
        L, Lt, ms, nch = G8.CONF[name]; Xp, cb = pickle.loads(combi_path(L).read_bytes()); g = R.F.Geo(cb, Xp, X.mets(L)[ch](e))
        bl = G8.blocks(Lt)[k::nch]; kinds = KINDS[name]; per = {kd: {} for kd in kinds}; vals = {kd: {} for kd in kinds}
        for m in ms:
            for sgn in (1, -1):
                key = str(round(sgn * m, 6)); v = {kd: [] for kd in kinds}
                for th, w in bl:
                    R.set_bloch(g, th); r = bos_logdets(g, sgn * m, kinds)
                    for kd in kinds: v[kd].append(r[kd])
                for kd in kinds:
                    per[kd][key] = v[kd]; vals[kd][key] = math.fsum(w * x for (_, w), x in zip(bl, v[kd]))
        r = dict(task=list(a), L=L, Lt=Lt, nblocks=sum(w for _, w in bl), chunks=nch, logdet=vals, block_logdet=per,
                 block_weight=[w for _, w in bl], thetas=[list(th) for th, _ in bl], nrisky=int(g.nrisky),
                 cpu_s=time.process_time() - t0, meta=X.META())
        if record:
            p = rec_path(name, ch, k); p.parent.mkdir(parents=True, exist_ok=True); p.write_text(json.dumps(r) + '\n')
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
        name, ch = sys.argv[2], sys.argv[3]; L = G8.CONF[name][0]; c = combi(L)
        r = task((name, ch, dict(G8.BUILDS)[ch], 0), record=False); print('combi s', c, 'task cpu s', r['cpu_s'], r.get('error', ''))
        f8 = json.loads((ROOT / 'results/EX-GC158/records' / f'{name}_{ch}_c0.json').read_text())
        print('GC158 fermion task cpu s (PC)', f8['cpu_s'])
        print(json.dumps({kd: dict(list(v.items())[:2]) for kd, v in r['logdet'].items()}))
        sys.exit()
    if mode == 'run':
        OUT.mkdir(parents=True, exist_ok=True)
        for name in ORDER:
            L = G8.CONF[name][0]; c = combi(L)
            if c: log(dict(task=['combi', L], cpu_s=c))
            todo = [t for t in tasks() if t[0] == name and not rec_path(t[0], t[1], t[3]).exists()]
            nw = min(NW, 3) if L >= 256 else (min(NW, 5) if L >= 128 else NW)   # GC158: L = 256 combi ~8 GB peak; keep RAM < 13 GB
            if used_h() >= STOP_H: print('stop reached'); break
            with Pool(nw) as pool:
                for r in pool.imap_unordered(task, todo): log(r)

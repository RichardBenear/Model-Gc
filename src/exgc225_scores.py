"""EX-GC225 aggregate all pairs. Columns are phase then density launches."""
from exgc225 import np,json,M,LEVEL,OUT

WINDOWS = [(5,30),(30,60),(60,120)]


def rate(g,lo,hi):
    x = np.arange(lo,hi+1,dtype=float)
    x -= x.mean()
    return np.einsum("i,sij->sj",x,g[:,lo:hi+1])/(x@x)


def onset(r,k=7,cut=.05):
    ok = (r>cut).sum(0)>=k
    return next((i for i in range(len(ok)) if ok[i:].all()),None)


def load(n,s,dt=.04):
    with np.load(OUT/f"n{n}_s{s}_{dt:.2f}.npz") as d:
        return dict(d)


def main():
    report = {}
    for n in (256,1024):
        runs = [load(n,s) for s in range(8)]
        half = load(n,0,.02)
        checks = {k:float(max(a[k] for a in runs+[half])) for k in ("drift","norm","gap20","gap40")}
        checks["matching"] = float(max(abs(d["H"][:M]-d["H"][M:]).max() for d in runs+[half]))
        checks["exactFailures"] = {f"{s}_{t}":np.flatnonzero(abs(d[f"echo{t}"][0]-1)>.1).tolist()
            for s,d in enumerate(runs+[half]) for t in (20,40) if np.any(abs(d[f"echo{t}"][0]-1)>.1)}
        def collect(k):
            return np.stack([r[k] for r in runs])
        energy = collect("H")[:,:M]
        g = collect("growth")
        rates = [rate(g,*win) for win in WINDOWS]
        late = rates[-1]
        trace = collect("trace")
        obs = trace[:,60:].mean(1)
        obs[:,2] -= trace[:,0,2]
        assert np.isfinite(g).all() and np.isfinite(obs).all()
        check = rate(np.stack([g[0],half["growth"]]),60,120)
        checks["step"] = [[onset(x[None,j:j+M],1) for x in check] for j in (0,M)]
        checks["stepMedianAbsoluteRateShift"] = float(np.median(abs(check[1]-check[0])))
        print(n,checks)
        result = dict(checks=checks,groups={},rates=[r.tolist() for r in rates])
        for j,label in [(0,"phase"),(M,"density")]:
            sl = slice(j,j+M)
            stats = {}
            for window,r in zip(WINDOWS,rates):
                rr = r[:,sl]
                stats[str(window)] = dict(median=np.median(rr,0).tolist(),
                       above=(rr>.05).sum(0).tolist(),threshold=onset(rr),
                       alternate=[onset(rr,k,c) for k,c in [(7,.02),(7,.1),(6,.05),(8,.05)]])
            print(label,[(w["threshold"],w["alternate"]) for w in stats.values()])
            result["groups"][label] = dict(windows=stats,globalPhase=np.median(obs[:,0,sl],0).tolist(),
                edge=np.median(obs[:,1,sl],0).tolist(),transfer=np.median(obs[:,2,sl],0).tolist())
            for t in (20,40):
                a = collect(f"echo{t}")[:,:,j-j//M:j-j//M+M-1]
                both = abs(a-1)<=.1
                result["groups"][label][f"echo{t}"] = dict(passed=both.all(1).sum(0).tolist(),
                        eligible=both[:,0].sum(0).tolist())
        diff = late[:,M:]-late[:,:M]
        result.update(energy=np.percentile(energy,[0,50,100],axis=0).tolist(),
                      d=np.median(collect("d"),0).tolist(),levels=LEVEL.tolist(),
                      medianDelta=np.median(diff,0).tolist(),densityFaster=(diff>0).sum(0).tolist())
        for i,a in enumerate(LEVEL):
            print(a,*[f"{v:.4f}" for v in (np.median(energy[:,i]),np.median(late[:,i]),
                   np.median(late[:,M+i]),np.median(diff[:,i]))],
                   (late[:,i]>.05).sum(),(late[:,M+i]>.05).sum())
        report[n] = result
    (OUT/"scores.json").write_text(json.dumps(report,indent=1,allow_nan=False)+"\n")


if __name__=="__main__":
    main()

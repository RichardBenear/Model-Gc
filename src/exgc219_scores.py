"""Reduce stored traces. Frequency in cycles per auxiliary time unit."""
from exgc219 import OUT, NAMES, FIELDS, np, json


def spectrum(x, floor):
    power = abs(np.fft.rfft(x-x.mean()))**2
    power[0] = 0
    k = int(power.argmax())
    fraction = float(power[max(1,k-1):k+2].sum()/max(power.sum(),1e-30))
    swing = float(np.ptp(x))
    return dict(f=k/100,swing=swing,share=fraction,
                passed=k>=4 and fraction>=.4 and swing>=floor)


def score(path):
    n,seed,kind = path.stem.split("_")
    d = np.load(path)
    meta = json.loads(str(d["meta"]))
    assert np.isfinite(d["trace"]).all()
    ref = n+"_"+seed+".json"
    runs = {}
    for j,name in enumerate(NAMES):
        a = d["trace"][:,:,j]
        late = a[500:]
        means = dict(zip(FIELDS,late.mean(0)))
        r = means["R"]
        runs[name] = row = dict(late=means,initial=a[0,0],H=a[0,-2],
            min=late[:,0].min(),high=bool(r>=.95 and late[:,0].min()>=.90),
            drift=max(abs(a[:,-2]-a[0,-2])),norm=max(abs(a[:,-1])))
        if "half" in d:
            row["step"] = abs(d["half"][500:,0,j].mean()-r)
        if kind=="closed" and j<3:
            if j:
                old = json.loads((OUT.parent/"EX-GC218"/ref).read_text())[name]["main"]
            else:
                old = json.loads((OUT.parent/"EX-GC217"/ref).read_text())["main"]
            row["archive"] = abs(old["late"]["R"]["mean"]-r)
        for label,window in (("early",a[:500]),("last",a[500:1000])):
            row[label] = dict(R=spectrum(window[:,0],.02),P=spectrum(window[:,3],.1))
    return dict(meta=meta,runs=runs)


if __name__ == "__main__":
    data = {}
    for n in (128,512,2048):
        for s in range(4):
            paths = [OUT/f"n{n}_s{s}_{k}.npz" for k in ("closed","periodic")]
            assert np.array_equal(*[np.load(p)["phase"][:,3] for p in paths])
            for p in paths:
                data[p.stem] = score(p)
    rows = [row for v in data.values() for row in v["runs"].values()]
    print({k:max(r.get(k,0) for r in rows) for k in ("drift","norm","step","archive")})
    for n in (128,512,2048):
        for k in ("closed","periodic"):
            group = [data[f"n{n}_s{s}_{k}"] for s in range(4)]
            print(n,k,"gap,degree",*[round(np.median([d["meta"][f] for d in group]),4) for f in ("gap","degree")])
            for name in NAMES:
                rr = [d["runs"][name] for d in group]
                print(name,*(round(np.median([r["late"][f] for r in rr]),4) for f in ("R","edge","shell","core")),
                      sum(r["high"] for r in rr),
                      *[sum(r[t][a]["passed"] for r in rr) for t in ("early","last") for a in ("R","P")],
                      *[round(np.median([r["last"][a][f] for r in rr]),4) for a in ("R","P") for f in ("f","swing")])
    (OUT/"scores.json").write_text(json.dumps(data,indent=1,allow_nan=False)+"\n")

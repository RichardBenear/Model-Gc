"""Reduce archived signed phase traces, preserving per-run diagnostics."""
from exgc220 import OUT, SIZES, np, json


def forecast(q):
    return np.sqrt(q*(q+16))/(2*np.pi)


def measure(a):
    x = a[:-1,0]
    power = abs(np.fft.rfft(x-x.mean()))**2
    power[0] = 0
    power /= power.sum()
    f = np.arange(len(power))/60
    k = int(power.argmax())
    share = power[k-1:k+2].sum()
    center = power@f
    return dict(peak=f[k],center=center,width=np.sqrt(power@(f-center)**2),
                share=share,line=int(share>=.4),energy=a[0,1],
                drift=max(abs(a[:,1]-a[0,1])),norm=max(abs(a[:,2])))


def main():
    records, groups, checks = [], [], []
    for n in SIZES:
        for s in range(4):
            d = np.load(OUT/f"n{n}_s{s}.npz")
            if "control" in d:
                control = measure(d["control"][:,:,0])
                control["prediction"] = forecast(float(d["gap"]))
            for j in range(8):
                r = measure(d["trace"][:,:,j])
                r.update(n=n,s=s,j=j,formula=forecast(d["rayleigh"][j]))
                records.append(r)
                if "half" in d:
                    h = measure(d["half"][:,:,j])
                    checks.append(dict(n=n,j=j,half=h,bins=round(abs(h["peak"]-r["peak"])*60),
                                       shift=abs(h["center"]/r["center"]-1)))
    for j in range(8):
        for n in SIZES:
            rr = [r for r in records if r["j"]==j and r["n"]==n]
            assert len(rr)==4
            med = {k:np.median([r[k] for r in rr]) for k in
                   ("peak","center","share","width","formula","energy")}
            med.update(n=n,j=j,lines=sum(r["line"] for r in rr),wave=4/np.sqrt(j%4+1))
            if n==256:
                pred = med.copy()
            for k in ("peak","center"):
                med[k+"Error"] = abs(med[k]/pred[k]-1)
                ref = med if j%4==0 else groups[(j//4)*12+SIZES.index(n)]
                med[k+"SpeedError"] = abs(med[k]*med["wave"]/(ref[k]*4)-1)
            med["passPeak"] = med["lines"]>=3 and bool(med["peakError"]<=.1)
            groups.append(med)
            print(j,n,med["lines"],*[f'{med[k]:.3f}' for k in
                  ("peak","center","width","share","formula","energy","peakError","centerError")])
    allruns = records+[c["half"] for c in checks]+[control]
    print("control",control)
    print("drift/norm",max(r["drift"] for r in allruns),max(r["norm"] for r in allruns))
    print("step",[(c["n"],c["j"],c["bins"],round(float(c["shift"]),4)) for c in checks if c["bins"]>1 or c["shift"]>.03])
    (OUT/"scores.json").write_text(json.dumps(dict(control=control,checks=checks,
        groups=groups,records=records),indent=1,allow_nan=False)+"\n")


if __name__ == "__main__":
    main()

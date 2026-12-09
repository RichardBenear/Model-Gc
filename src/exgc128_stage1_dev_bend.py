import sys; sys.path.insert(0,'.')
import numpy as np, time
import exgc128_waves as Wv
vs=float(sys.argv[1]); f=sys.argv[2]; b=float(sys.argv[3]); seed=int(sys.argv[4])
res={}
for tag,A,gam in (("flat",0.0,0.0),("g0",0.02,0.0),("g1",0.02,1.0)):
    t=time.time()
    Y=Wv.substrate_mapped(seed,vs,gam,A=A); geo=Wv.build(Y,lambda Z:Wv.lapse(Z,A))
    tr=Wv.track(f,geo,vs,b,weights=sys.argv[5] if len(sys.argv)>5 else "count"); res[tag]=tr
    print(f,tag,len(Y),"t",round(time.time()-t,1),"angle",Wv.angle(tr),"frac",tr[-1,3].round(3),"xc end",tr[-1,1].round(2),flush=True)
a0=Wv.angle(res["g0"])-Wv.angle(res["flat"]); a1=Wv.angle(res["g1"])-Wv.angle(res["flat"])
print(f,b,seed,"bend g0",a0,"g1",a1,"ratio",a1/a0)
np.save(f"/tmp/dev128/tr_{f}_{b}_{seed}.npy",np.array([res[k] for k in ("flat","g0","g1")]))

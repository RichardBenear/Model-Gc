import sys; sys.path.insert(0,'.')
import numpy as np, time, scipy.sparse as sp, scipy.sparse.linalg as sl
import exgc128_waves as Wv
vs=float(sys.argv[1]); geom=sys.argv[2]=="geom"
Y=Wv.substrate_mapped(11,vs,0,A=0); geo=Wv.build(Y,lambda Z:Wv.lapse(Z,0))
t=time.time()
r=Wv.Run("kg",geo,vs,8.0,0.05)
if geom:
    cx=geo['cx']; ab=np.zeros(cx.V); np.add.at(ab,cx.T.ravel(),np.repeat(geo['A']/3,3))
    ab[ab==0]=vs; r.Mv=ab; r.Mm=sp.diags(ab); r.lhs=sl.splu((r.Mm+0.05**2/4*r.S).tocsc())
out=[]
for n in range(1,881):
    r.step()
    if n%10==0:
        c,w=r.centroid(); out.append((n*0.05,c[0],c[1],w))
tr=np.array(out); print(vs,geom,"frac",tr[[20,40,60,-1],3].round(3),"xc",tr[[20,40,60,-1],1].round(2),"angle flat",Wv.angle(tr),"t",round(time.time()-t))

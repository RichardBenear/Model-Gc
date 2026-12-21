# Claude check of EX-GC159-P25 (2026-12-21): moment identities, partial fraction, Whitney bound d(p)>=p^2,
# the 34.37 lower bound, and a direct midpoint-grid estimate of the signed critical coupling. Seconds to run.
import numpy as np
w=np.array([1,-2,9/7,-2/7]); b=np.array([.3,.6,.9,1.2]); a=b**2-b[0]**2
print("moments",[float(np.sum(w*a**k)) for k in range(4)], "b^4",float(np.sum(w*b**4)))
p=np.linspace(-np.pi,np.pi,200001); d=6*(1-np.cos(p))/(2+np.cos(p)); print("min d-p^2",(d-p**2).min())
S=float(np.sum(w[1:]*a[1:]*np.log(a[1:]))); print("S",S,"gc bound",np.pi**2/S, "ratio",np.pi**2/S/0.71691619)
def R(x): return sum(wi/(x+ai) for wi,ai in zip(w,a))
x=np.array([0.1,1.,5.]); print("R vs closed", R(x), .27*.72*1.35/(x*(x+.27)*(x+.72)*(x+1.35)))
for N in (48,96):
  q=(np.arange(N)+0.5)/N*2*np.pi-np.pi; dq=6*(1-np.cos(q))/(2+np.cos(q))
  tot=0.; totu=0.
  for i in range(N):
    F=dq[i]+dq[:,None,None]+dq[None,:,None]+dq[None,None,:]
    tot+=R(F).sum(); totu+=(1/F).sum()
  mR=tot/N**4; mu=totu/N**4
  print(N,"<R(F)>",mR,"gc signed",1/(16*mR),"gc unsigned",1/(16*mu))

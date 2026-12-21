"""EX-GC160 desk: continuum PV design A axial-torsion stiffness K_T(q) (transverse: mass + q^2 pieces) and K_L(q) (mass piece),
normalised to GC130 (4 tastes, K0 = 4 sum c m^2 ln m^2 /(2 pi^2)). Seconds. CVM, our construction."""
import numpy as np
m=np.array([.1,.2,.3,.4,.5,.6]); c=np.array([1,1,1,-10.8,11.0909090909091,-3.290909090909094])
c[3:]=np.linalg.solve(np.array([[1,1,1],[.16,.25,.36],[.16**2,.25**2,.36**2]]),-np.array([3,(m[:3]**2).sum(),(m[:3]**4).sum()]))
xg,wg=np.polynomial.legendre.leggauss(200); x=(xg+1)/2; wx=wg/2
def K(q2):
    q2=np.asarray(q2,float)[...,None,None]; X=x[:,None]
    L=np.log(m**2+X*(1-X)*q2)
    t=(c*(m**2*L + q2*X*(1-X)*L)).sum(-1)
    return 4/(2*np.pi**2)*(wx*t).sum(-1)
print("c",c,"K0",K(0.0))
for q in [0.0982,0.2,0.3,0.4,0.5,0.6,0.8,1.0,1.5,2,3]:
    print(q, K(q*q), K(q*q)/K(0.0))
for k in [0.05,0.1,0.15,0.19]:
    print("kappa",k,K(-k*k)/K(0.0))
def KL(q2):
    q2=np.asarray(q2,float)[...,None,None]; X=x[:,None]
    L=np.log(m**2+X*(1-X)*q2)
    return 4/(2*np.pi**2)*(wx*(c*(m**2*L)).sum(-1)).sum(-1)
print("long")
for q in [0.0982,0.2,0.4,0.8,1.0,1.5,2,3,np.pi]: print(q, KL(q*q)/KL(0.0), K(q*q)/K(0.0))
qs=np.linspace(0.5,3.2,2701); r=K(qs**2)/K(0.0); print("T hits 1/8 at q=",qs[np.argmax(r<=0.125)])
rl=KL(qs**2)/KL(0.0); print("L hits 1/8 at q=",qs[np.argmax(rl<=0.125)] if (rl<=.125).any() else None)
for k in [0.1,0.19]: print("kappa",k,"L",KL(-k*k)/KL(0.0))

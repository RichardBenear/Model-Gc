"""EX-GC160 desk: leading scalar-exchange feedback with a momentum-dependent axial stiffness K(q) on the P25/P26 fixed-offset
family (nu = 16), continuum. Compares with the constant-K value 2/nu of P26. Seconds. CVM, our construction."""
import numpy as np
w=np.array([1,-2,9/7,-2/7]); a=np.array([0,.27,.72,1.35]); nu=16
xg,wg=np.polynomial.legendre.leggauss(200); x=(xg+1)/2; wx=wg/2
def K(q2,y=0.0):
    q2=np.asarray(q2,float)[...,None,None]; X=x[:,None]; M=a+y
    L=np.log(np.maximum(M,1e-300)+X*(1-X)*q2)
    t=(w*(M*L + q2*X*(1-X)*L)).sum(-1)
    return (nu/4)/(2*np.pi**2)*(wx*t).sum(-1)
def R(x2,y=0.0): return sum(wi/(x2+ai+y) for wi,ai in zip(w,a))
S=np.sum(w[1:]*a[1:]*np.log(a[1:]))
print("K0",K(1e-12),"2S/pi^2",2*S/np.pi**2)
for y in (1e-6,0.01,0.09):
  u=np.linspace(-12,8,40001); q=np.exp(u); q2=q*q
  f=R(q2,y)/K(q2,y)*q**4/(8*np.pi**2)   # d4q/(2pi)^4 = q^3 dq/(8 pi^2); dq = q du
  F=4*np.trapezoid(f,u)
  I=np.trapezoid(R(q2,y)*q**4/(8*np.pi**2),u)
  print("y",y,"feedback momentum-dependent K:",F,"constant-K value 4I/K0:",4*I/K(1e-12,y), "2/nu",2/nu)
for qq in (0.5,1,1.5,2,3,5): print(qq,K(qq*qq)/K(1e-12))

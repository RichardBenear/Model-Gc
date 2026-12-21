"""P18. Direct sums and finite eigenproblems on the archived P17 profiles."""
import os
for key in ['OPENBLAS_NUM_THREADS','MKL_NUM_THREADS','OMP_NUM_THREADS']:os.environ[key]='1'
from pathlib import Path
import sys,json
import numpy as np
from scipy.linalg import eigh
path=Path(sys.argv[1]) if len(sys.argv)>1 else Path(__file__).resolve().parents[1]/'P17'/'results.json'
def scalar(A,B):
    D=np.roll(np.eye(len(A)),-1,axis=0)-np.eye(len(A))
    c=np.exp(-(B+np.roll(B,-1))/2)
    T=np.exp(-A)
    H=np.eye(len(A))+D.T@(c[:,None]*D)
    lam,f=eigh(H,np.diag(T),subset_by_index=[0,0])
    l=lam[0]; f=f[:,0]; den=np.sqrt(l*(4+l))
    qA=l*T*f*f/den
    u=c*(D@f)**2
    qB=-(u+np.roll(u,1))/(2*den)
    return 2*np.arcsinh(np.sqrt(l)/2),qA,qB
def support(A,B,C,subdiv):
    # Interpolate A,B linearly. Integrate from zero traction at pi to 0.
    half=len(A)//2
    x=np.linspace(0,half,subdiv*half+1)
    a,b=[np.interp(x,np.arange(len(z)),z) for z in [A,B]]
    y=(1+np.cos(np.pi*x/half))*np.exp(-b/2)
    increments=(y[1:]+y[:-1])*np.diff(a)/2
    p=np.exp(b[::subdiv]/2)*np.r_[np.cumsum(increments[::-1])[::-1],0][::subdiv]
    return np.r_[p,p[-2:0:-1]]
out=[]
for r in json.loads(path.read_text())['actual']:
    if not r.get('good'):continue
    A,B=np.split(np.array(r['x']),2)
    n=len(A); C=np.cos(2*np.pi*np.arange(n)/n)
    J=r['src'];mA,mB=-np.array(r['means'])/J
    E,F,G=scalar(A,B)
    harmonic=lambda y: 2*np.mean(C*y)
    amp=harmonic(F)
    assert amp>0
    p=support(A,B,C,128)
    assert np.max(np.abs(p-support(A,B,C,64)))<1e-6
    fd=[]
    for j in range(2):
        step=1e-4
        dA,dB=np.eye(2)[j]*step
        deriv=(scalar(A+dA,B+dB)[0]-scalar(A-dA,B-dB)[0])/(2*step)
        fd.append(abs(deriv-sum([F,G][j])))
    assert max(fd)<1e-7
    out.append(dict(a=r['a'],J=J,needA=mA,needB=mB,
        residualOverJ=r['res']/J,negativeSites=int(np.sum(C+mA<-r['res']/J)),
        lowerMeanResidual=.5-mA,hydroMeanB=-p.mean()/2,
        hydroCentrePressure=p[0],hydroMin=p.min(),gap=E,scalarHarmonicA=amp,
        scalarMeanA=F.mean()/amp,scalarMeanB=G.mean()/amp,
        scalarHarmonicB=harmonic(G)/amp,scalarFDerror=max(fd)))
print(json.dumps(out,indent=2))

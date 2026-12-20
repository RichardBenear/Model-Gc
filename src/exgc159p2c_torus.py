"""GC159 P2c, finite-torus comparison in GC137 ln determinant conventions."""
import os,time,json
for k in ('OPENBLAS_NUM_THREADS','MKL_NUM_THREADS','OMP_NUM_THREADS'): os.environ[k]='1'
t=time.process_time()
import numpy as np
from scipy.special import kv
from exgc137 import cont_F
PV=[(.3,1.),(.6,-2.),(.9,9/7),(1.2,-2/7)]
def shells(R):
    # Multiplicity and total w0^2 w1^2 in a cube, using polynomial convolution.
    v=np.arange(-R,R+1)**2
    p=np.bincount(v).astype(float)
    q=p*np.arange(len(p))
    a=np.convolve(p,p)
    return np.convolve(a,a)[1:],np.convolve(a,np.convolve(q,q))[1:]
def response(L,R):
    count,cross=shells(R)
    s=np.arange(1,len(count)+1)
    sign=1.-2*(s%2)
    a=L**2*s/4
    def term(m):
        I=lambda j:2*(m*m/a)**(j/2)*kv(j,2*m*np.sqrt(a))
        return float(-L**4/(8*np.pi**2)*np.sum(sign*(I(4)*L**4*cross/4-I(3)*L**2*s*count/8)))
    vals=[term(m) for m,c in PV]
    return dict(L=L,R=R,flav=vals,total=sum(v*c for v,(m,c) in zip(vals,PV)))
def direct(e):
    # sqrt of the two by two shear block, including the second derivative
    b=np.eye(4); u=np.arcsinh(e)/2
    b[0,0]=b[1,1]=np.cosh(u); b[0,1]=b[1,0]=np.sinh(u)
    return sum(c*cont_F(8*b,m,R=10) for m,c in PV)
if __name__=='__main__':
    rows=[response(l,r) for l in (4,5,6,8,12,16,24,32) for r in (20,32)]
    f0=direct(0.)
    fd={str(h):(direct(h)+direct(-h)-2*f0)/h**2 for h in (.004,.002,.001)}
    record=dict(rows=rows,fd_L8_R10=fd,exact_L8_R10=response(8,10),cpu_s=time.process_time()-t)
    with open('torus_response.json','w') as f: json.dump(record,f,indent=2)
    print(record['cpu_s'],fd)

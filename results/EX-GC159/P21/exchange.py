"""Run with src on PYTHONPATH. P17 supplies the determinant and vertex blocks."""
import sys,time,json,itertools
from pathlib import Path
if __file__!='<stdin>':
    sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'P17'))
from model17 import Model,np,t0,K
def test(n,L,h):
    M=Model(n,L)
    impulse=np.eye(2*n)[[0,n]]*h
    cols=np.array([(M.eval(x)[1]-M.eval(-x)[1])/(2*h) for x in impulse])
    H=np.fft.fft(cols.reshape(2,2,n),axis=-1).transpose(2,1,0)
    err=np.max(np.abs(H-H.conj().transpose(0,2,1)))
    assert err<1e-7 and np.max(abs(H.imag))<1e-7
    H=(H.real+H.real.transpose(0,2,1))/2
    e,U=np.linalg.eigh(H[1:])
    pos=(U*np.maximum(1/e,0)[:,None,:])@U.transpose(0,2,1)
    full=np.linalg.inv(H[1:])
    ci=np.array([1.,-1/3])
    cost=ci@H[1:]@ci
    methods=dict(positive=pos,signed=full)
    if cost.min()>0:methods['CI']=np.outer(ci,ci)/cost[:,None,None]
    # Unit impulse derivatives converted to unit-amplitude plane-wave vertices
    db=(M.basis(impulse)-M.basis(-impulse))/(2*h)
    B=np.fft.ifft(np.fft.fft(db,axis=-2),axis=-1)*n
    ix=np.arange(n)
    q=(ix[:,None]-ix[None,:])%n
    inv={k:np.concatenate([np.zeros((1,2,2)),v])[q] for k,v in methods.items()}
    z=2*np.pi*ix/n
    def d(k):return 6*(1-np.cos(k))/(2+np.cos(k))
    cases=[]
    for T in (4,8,16,32):
        low={}
        best={k:[-np.inf] for k in methods}
        for a,b,c in itertools.product(range(T//2),repeat=3):
            if a>b:continue
            p=(2*np.array([a,b,c])+1)*np.pi/T
            F=d(z)+sum(d(p))
            f=np.r_[1,np.sqrt(d(p))]
            scale=np.cos(p/2)**2
            gram=np.zeros((n,n,2,2))
            j=0
            for u,l,i,s in M.edges:
                V=B[:,j]*f[i]
                j+=1
                if i==0:
                    V=V+B[:,j]*np.prod(np.where(K.TAU[u,1:]==0,scale,1))
                    j+=1
                gram+=np.einsum('aij,bij->ijab',V,V.conj()).real
            # Include both off-diagonal parity blocks and trace-average
            gram=(gram+gram.transpose(1,0,2,3))/16
            for name,G in inv.items():
                W=(gram*G).sum((2,3))/(n*T**3*np.sqrt(F[:,None]*F[None,:]))
                assert np.max(abs(W-W.T))<1e-7
                val=np.linalg.eigvalsh(W)[-1]
                if a==b==c==0:
                    low[name]=[val,float(W[0,1])]
                if val>best[name][0]:best[name]=[val,[a,b,c],float(W[0,1])]
        rms=np.sqrt(np.trace(pos,axis1=1,axis2=2).sum()/(n*T**3))
        cases.append(dict(T=T,best=best,lowest=low,rms=rms))
        if time.process_time()-t0>300:raise TimeoutError
    return dict(n=n,L=L,h=h,err=err,zero=float(abs(H[0]).max()),eig=e[:n//2].tolist(),
                ci=cost[:n//2].tolist(),clockInverse=full[:n//2,0,0].tolist(),cases=cases)
records=[]
for n,L,h in [(8,12,.0002),(16,12,.0002),(16,16,.0002),(16,16,.0001),(16,20,.0002),(24,16,.0002)]:
    records.append(test(n,L,h))
print(json.dumps(dict(records=records,cpu=time.process_time()-t0),indent=2))

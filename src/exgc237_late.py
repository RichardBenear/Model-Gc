"""Post hoc linear-response map, no random sampling, and later probe."""
from exgc237 import *

def tangent(L,eps,phase,dt):
    w,V=np.linalg.eigh(L.toarray())
    H=(V*np.exp(-.5j*dt*w))@V.T
    z=np.exp(1j*phase)
    J=np.diag(1j*z)
    for _ in range(round(.35/dt)):
        z,J=H@z,H@J
        factor=np.exp(-1j*dt*(eps+8*(abs(z)**2-1)))
        J=factor[:,None]*(J-16j*dt*z[:,None]*(z.conj()[:,None]*J).real)
        z,J=H@(factor*z),H@J
    q=(J/z[:,None]).imag
    q/=np.linalg.norm(q,axis=1)[:,None]
    D=cdist(q,q)
    S=q@q.T
    near,_=decode(S)
    A=np.zeros_like(D)
    A[np.arange(N)[:,None],near]=1
    U=normalized(np.maximum(A,A.T))[2][:,:4]
    M=cdist(U,U)
    return z,M/rms(M[np.triu_indices(N,1)]),D

def test(row,dt=.025,h=.0001):
    s=row['seed']
    X,L,eps=geometry(N,s,4)
    old=np.load(OUT/f'seed{s}.npz')
    ij=tuple(old['endpoints'])
    emit=np.array(row['emitters'])
    pairs=np.searchsorted(np.sort(emit),ij[0])
    pairs=(np.argsort(emit)[pairs],ij[1])
    assert np.array_equal(emit[pairs[0]],ij[0])
    kicks=np.zeros((3,N))
    kicks[1:,row['sites']]=np.eye(2)
    maps=[]; times=[]
    for kick in kicks:
        z,M,D=tangent(L,eps,kick,dt)
        T,_,_=probe(L,eps,np.zeros(N),emit,pairs,dt,h,z)
        times.append(T[0])
        maps.append([M[ij],D[ij]])
    out={}
    for label,t in [('same',old['probe'][:,0]),('later',np.array(times))]:
        delta=t[1:]-t[0]
        for i,name in enumerate(['neighbor','chord']):
            m=np.array(maps)[:,i]
            x=m[1:]-m[0]
            out[label+name]=dict(base=rank(m[0],t[0]),timeRMS=rms(delta),
                same=[rank(x[j],delta[j]) for j in range(2)],
                wrong=[rank(x[1-j],delta[j]) for j in range(2)])
    return out

if __name__=='__main__':
    start=time.process_time()
    rows=json.loads((OUT/'scores.json').read_text())
    data=[test(r) for r in rows]
    check=[test(rows[0],.0125),test(rows[0],h=.00005)]
    (OUT/'sensitivity.json').write_text(json.dumps(dict(rows=data,checks=check),indent=2)+'\n')
    for key in data[0]:
        print(key, np.median([r[key]['base'] for r in data]),np.median([r[key]['timeRMS'] for r in data]))
        for k in ['same','wrong']:
            print(k,np.round([np.mean(r[key][k]) for r in data],3))
    print('CPU seconds',time.process_time()-start)

"""Post-hoc conditioning check. Combine paired mass terms analytically before summing modes."""
from gc163e import np, time, start, modes, stencil, Path, json
r=json.loads(Path('results.json').read_text())
out=[]
for p in (2,4):
    st=stencil(p,.002)
    for L in (4,6,64):
        if L%p: continue
        sums=np.zeros(3)
        for co,si in modes(p,L):
            w,u,v=(co@st[:,:,0].T.copy()).T
            b,c,d=(si@st[:,:,1:].transpose(1,0,2).reshape(15,12).copy()).reshape(-1,3,4).transpose(1,0,2)
            n=np.linalg.norm(b,axis=1)
            zero=n<1e-10
            if zero.any():
                assert max(abs(si[zero]).flat)<1e-10
                n[zero]=1
            g=(b*c).sum(1)/n
            h=((c*c+b*d).sum(1)-g*g)/n
            n[zero]=g[zero]=h[zero]=0
            a=n+1j*w
            z=a*a
            zp=2*a*(g+1j*u)
            zpp=2*((g+1j*u)**2+a*(h+1j*v))
            for i,s in enumerate([1.,.125,.0625]):
                t=s*s
                terms=[z+t*m*m for m in (.3,.6,.9,1.2)]
                R=(.27*.72*1.35*t**3)/(terms[0]*terms[1]*terms[2]*terms[3])
                sums[i]+=2*np.sum((R*(zpp-zp*zp*sum(1/f for f in terms))).real)
        for v,s in zip(sums,[1.,.125,.0625]):
            orig=next(a['U'] for a in r['rows'] if (a['P'],a['L'],a['s'])==(p,L,s))
            out.append(dict(P=p,L=L,s=s,stable=v,delta=v-orig))
        print(p,L,out[-1],flush=True)
Path('verification.json').write_text(json.dumps(dict(cpu=time.process_time()-start,rows=out),indent=2)+'\n')

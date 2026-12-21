"""Post hoc independent full LU for L6 seed 1 B at all three strains."""
from run import ref,T,F,M,R,masses,np,threadpool_limits,time,json,Path,la
start=time.process_time()
r=ref[6,1]
rng=np.random.default_rng(int(np.random.SeedSequence(r['seed_input']).generate_state(1)[0]))
x=rng.random((rng.poisson(6**4),4))*6
with threadpool_limits(limits=1,user_api='blas'):
    flat=M.mets(6)['cos1'](0.)
    xf=T.relax(x,6,flat)
    cb=F.Combi(xf,flat,6)
    assert not cb.incomplete
    logs=[]
    for e in (0.,.001,-.001):
        g=F.Geo(cb,xf,M.mets(6)['uni'](e) if e else flat,
                risky=None if e else np.zeros(len(x),bool))
        assert not g.incomplete and not g.onesided
        row=[]
        with threadpool_limits(limits=5,user_api='blas'):
            for m in masses:
                a=g.operator(m).toarray(order='F')
                lu,piv=la.lu_factor(a,overwrite_a=True,check_finite=False)
                row.append(float(np.log(abs(lu.diagonal())).sum()))
                del a,lu
        logs.append(row)
        print(e,time.process_time()-start,flush=True)
a,b,c=np.array(logs)
v=((b-a)+(c-a))/1e-6
u=v.reshape(2,4)@np.array([1,-2,9/7,-2/7])
result=dict(seed=1,tag='B',logs=logs,signed=u.tolist(),even=u.mean(),cpu=time.process_time()-start)
Path('verify.json').write_text(json.dumps(result,indent=1)+'\n')
print(result['even'])

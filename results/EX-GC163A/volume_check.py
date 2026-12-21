"""Supplementary check against P2d L4_s0..5.json, geometry[*].minV (flat,+,-)."""
from gc163a import np, L, I, generate, images, cKDTree, ConvexHull, json, Path, time
from scipy.spatial import HalfspaceIntersection
ref=np.array([[0.634910313720239, 0.6348878292458252, 0.6349325908269658], [0.7014364612440195, 0.7016076790002936, 0.7012668546951042], [0.6682768208687545, 0.668285493659923, 0.6682693080871424], [0.7540712061960012, 0.7540645613123923, 0.7540781748974338], [0.6909255091132819, 0.6908203692778785, 0.6910311506202966], [0.6395815078424502, 0.6394936492045348, 0.6396696897142511]])
start=time.process_time()
rows=[]
for s in range(6):
    rng=np.random.default_rng(int(np.random.SeedSequence([20261220,159,4,L,s]).generate_state(1)[0]))
    x=rng.random((rng.poisson(L**4),4))*L
    for j,e in enumerate((0.,.001,-.001)):
        G=I.copy()
        G[0,0]=G[1,1]=np.hypot(1,e)
        G[0,1]=G[1,0]=e
        A=np.linalg.cholesky(G).T
        y,_=generate(x,A,150,None)
        z=y%L
        tiled=(z[None,:,:]+L*images[:,None,:]).reshape(-1,4)@A.T
        tree=cKDTree(tiled)
        vols=[]
        for p in z@A.T:
            d,ix=tree.query(p,k=258)
            if d[-1]<2.9:
                d,ix=tree.query(p,k=514)
            v=tiled[ix[1:-1]]-p
            h=HalfspaceIntersection(np.c_[v,-.5*(v*v).sum(1)],np.zeros(4)).intersections
            assert 2*np.linalg.norm(h,axis=1).max()<min(d[-1],3.99)
            vols.append(ConvexHull(h).volume)
        assert time.process_time()-start<120
        rows.append(dict(seed=s,e=e,N=len(x),archive=ref[s,j],computed=min(vols),
                         delta=min(vols)-ref[s,j],total=sum(vols)))
out=dict(rows=rows,max_abs_error=max(abs(r['delta']) for r in rows),cpu_s=time.process_time()-start)
Path('volume_check.json').write_text(json.dumps(out,indent=2)+'\n')
print(out['max_abs_error'],out['cpu_s'])

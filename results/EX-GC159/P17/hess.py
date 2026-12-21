from model17 import *
for name in sys.argv[1:]:
    records=[json.loads(r) for r in open(name+'.txt',encoding='utf-8-sig')]
    n=records[0]['n'];L=records[0]['L']
    M=Model(n,L)
    t=np.arange(n)*2*np.pi/n
    F=np.array([np.cos(i*t) for i in range(1,n//2+1)]+[np.sin(i*t) for i in range(1,n//2)])
    F/=np.linalg.norm(F,axis=1)[:,None]
    P=block_diag(F,F)
    for row in records[1:]:
        if row['a'] not in (.3,1):continue
        x=np.array(row['x']);g=M.eval(x)[1]
        h=.0002
        J=np.array([(M.eval(x+h*y)[1]-M.eval(x-h*y)[1])@P.T/(2*h) for y in P])
        A=(J+J.T)/2
        emit(name=name,a=row['a'],sym=np.max(abs(J-J.T)),eig=np.linalg.eigvalsh(A),tangent=1/np.linalg.inv(A)[0,0])

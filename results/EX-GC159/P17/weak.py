from model17 import *
for pair in sys.argv[1:]:
    n,L=map(int,pair.split(','))
    model=Model(n,L)
    # Fundamental positive clock and normal perturbations.
    C=np.cos(2*np.pi*np.arange(n)/n)
    B=block_diag(C,C)
    h=.0005
    M=np.array([(model.eval(h*d)[1]-model.eval(-h*d)[1])@B.T/(n*h) for d in B])
    emit(n=n,L=L,M=M,ratio=-M[0,1]/M[1,1],src=np.linalg.det(M)/M[1,1])

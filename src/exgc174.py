"""EX-GC174 desk check. No simulation, no fitted parameters.
Python 3 + NumPy + SciPy. Usage: python src/exgc174.py [output.json]
"""
import json, math, platform, sys, time
from pathlib import Path
import numpy as np
import scipy
from scipy.integrate import quad
from scipy.linalg import eigh
from scipy.special import exp1

def pair_cost(d, k=1., ell=1.):
    # Two constrained complementary proper lengths, not a metric field.
    return k/(16*ell**2)*(((ell+d)**2-ell**2)**2+((ell-d)**2-ell**2)**2)

def pair_poly(d,k=1.,ell=1.):
    return .5*k*d*d+k*d**4/(8*ell**2)

def ring_incidence(n, sign=1):
    D=np.zeros((n,n))
    for j in range(n):
        D[j,j]=-1
        D[j,(j+1)%n]=sign if j==n-1 else 1
    return D

def fd_hessian(fun,q,h=1e-4):
    n=len(q); E=np.eye(n)*h
    H=np.zeros((n,n))
    for i in range(n):
        for j in range(n):
            H[i,j]=(fun(q+E[i]+E[j])-fun(q+E[i]-E[j])-fun(q-E[i]+E[j])+fun(q-E[i]-E[j]))/(4*h*h)
    return H

def simplex_matrices(X):
    # columns of inv([1,X]) are barycentric affine functions.
    d=X.shape[1]; A=np.column_stack((np.ones(d+1),X))
    vol=abs(np.linalg.det(A))/math.factorial(d)
    gr=np.linalg.inv(A)[1:,:]
    M=vol*(np.ones((d+1,d+1))+np.eye(d+1))/((d+1)*(d+2))
    K=vol*gr.T@gr
    return M,K,gr,vol

def I1(x,a):
    # integral from a^2 to infinity: ds*s^-2 exp(-x*s).
    if x==0: return 1/a**2
    return float(np.exp(-a*a*x)/a**2-x*exp1(a*a*x))

def I0(x,a):
    # integral from a^2 to infinity: ds*s^-3 exp(-x*s).
    return float((np.exp(-a*a*x)/a**4-x*I1(x,a))/2)

def xlogx(x):
    return sum(v*math.log(v) for v in x if v>0)

def report():
    start=time.process_time()
    n=8; t=.5; k=t*t; ell=1.
    deltas=np.linspace(-.95,.95,51)
    poly_err=float(np.max(abs(pair_cost(deltas,k,ell)-pair_poly(deltas,k,ell))))
    D=ring_incidence(n)
    fd=fd_hessian(lambda q:np.sum(pair_cost(D@q,k,ell)),np.zeros(n))
    hess_err=float(np.max(abs(fd-k*D.T@D)))
    # 4D non-regular simplex, test relabelling + proper rotation/translation.
    X=np.array([[0.,0.,0.,0.],[1.,.1,.2,-.1],[.2,1.1,-.1,.15],[.05,.1,.9,.1],[.1,-.2,.1,1.2]])
    M,K,gr,V=simplex_matrices(X)
    Q,_=np.linalg.qr(np.array([[1.,2.,3.,1.],[0.,-1.,2.,3.],[2.,1.,0.,1.],[2.,0.,2.,1.]]))
    if np.linalg.det(Q)<0: Q[:,-1]*=-1
    Mr,Kr,_,_=simplex_matrices(X@Q+np.array([.2,1.,-.5,3.]))
    perm=np.array([3,1,4,2,0]); Mp,Kp,_,_=simplex_matrices(X[perm])
    # Finite difference of positive simplex gradient energy V*W(|grad q|)
    Hx=fd_hessian(lambda q:V*pair_cost(np.linalg.norm(gr@q)),np.zeros(5))
    # Independent Gaussian sum checks from quadrature.
    integral_err=0.
    for a in [.5,1.,2.]:
        for x in [0.,.02,.5,1.]:
            for p,f in [(2,I1),(3,I0)]:
                exact=quad(lambda s:math.exp(-x*s)/s**p,a*a,np.inf,epsabs=1e-12,epsrel=1e-12)[0]
                integral_err=max(integral_err,abs(exact-f(x,a)))
    data=[]
    spectrum_err=moment_err=0.
    for n in [4,6,8,12]:
        j=np.arange(n)
        B=4*t*t*np.sin(np.pi*j/n)**2
        F=4*t*t*np.sin(np.pi*(j+.5)/n)**2
        for sign,vals in [(1,B),(-1,F)]:
            D=ring_incidence(n,sign)
            spectrum_err=max(spectrum_err,float(np.max(abs(np.sort(vals)-np.linalg.eigvalsh(t*t*D.T@D)))))
        moments=[float(sum(F**p)-sum(B**p)) for p in range(n)]
        moment_err=max(moment_err,max(abs(x) for x in moments))
        for a in [.5,1.,2.]:
            b1=sum(I1(x,a) for x in B); f1=sum(I1(x,a) for x in F)
            b0=sum(I0(x,a) for x in B); f0=sum(I0(x,a) for x in F)
            for b in [1,4]:
                a0=b*n-4*n
                flat=b*b0-4*f0
                curv=b*b1/6+f1/3
                data.append(dict(n=n,a=a,b=b,t=t,m2_B=B.tolist(),m2_F=F.tolist(),
                    count_mismatch=a0,moment_F_minus_B=moments,
                    supertrace_F_minus_B_m2logm2=xlogx(F)-xlogx(B),
                    signed_flat_integral=flat,flat_action_density=-flat/(32*np.pi**2),
                    abs_flat_fraction_of_bare_fermion=abs(flat)/(4*f0),
                    signed_R_integral=curv,reference_induced_inverse_G=curv/(2*np.pi),
                    R_fraction_of_bare_fermion=curv/(f1/3)))
    tests=dict(pair_expansion_abs=poly_err,ring_hessian_abs=hess_err,
               external_gradient_hessian_abs=float(np.max(abs(Hx-K))),
               simplex_rotate_abs=float(max(np.max(abs(M-Mr)),np.max(abs(K-Kr)))),
               simplex_relabel_abs=float(max(np.max(abs(Mp-M[np.ix_(perm,perm)])),np.max(abs(Kp-K[np.ix_(perm,perm)])))),
               simplex_constant_mode_abs=float(np.max(abs(K@np.ones(5)))),
               simplex_mass_min=float(np.linalg.eigvalsh(M)[0]),
               simplex_generalized_eigenvalues=eigh(K,M,eigvals_only=True).tolist(),
               spectrum_abs=spectrum_err,power_moment_abs=moment_err,proper_time_quad_abs=integral_err)
    good=(poly_err<1e-12 and hess_err<1e-6 and tests["external_gradient_hessian_abs"]<1e-6
          and tests["simplex_rotate_abs"]<1e-12 and tests["simplex_relabel_abs"]<1e-12
          and tests["simplex_constant_mode_abs"]<1e-12 and tests["simplex_mass_min"]>0
          and min(tests["simplex_generalized_eigenvalues"])>-1e-10
          and spectrum_err<1e-12 and moment_err<1e-12 and integral_err<1e-10
          and all(r["reference_induced_inverse_G"]>0 for r in data))
    return dict(study="EX-GC174",kind="EXPLORATORY desk identities; no lattice gravity measurement",
                assumptions="physical scalar length coordinate; common proper-time bandwidth as continuum benchmark only",checks=tests,
                check_pass=bool(good),rows=data,platform=platform.platform(),python=platform.python_version(),
                numpy=np.__version__,scipy=scipy.__version__,worker_processes=1,
                process_cpu_seconds=time.process_time()-start)

if __name__=="__main__":
    r=report()
    out=Path(sys.argv[1]) if len(sys.argv)>1 else Path("EX-GC174_desk.json")
    out.write_text(json.dumps(r,indent=2,allow_nan=False)+"\n",encoding="utf-8")
    print(json.dumps(r["checks"],indent=2))
    for x in r["rows"]:
        if x["a"]==1:
            print("n,b",x["n"],x["b"],"flat fraction",x["abs_flat_fraction_of_bare_fermion"],
                  "1/G ref",x["reference_induced_inverse_G"],"STr",x["supertrace_F_minus_B_m2logm2"])
    sys.exit(0 if r["check_pass"] else 1)

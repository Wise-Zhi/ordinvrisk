"""Constrained alpha=0 ordinal probit estimation for latent mean LRT."""
import time
import numpy as np
from scipy.optimize import minimize

from . import estimation_bfi as est

def expand(x,alpha=0.):
    return np.r_[np.asarray(x,dtype=float),alpha]

def objective(x,data,model,nodes,jac=True):
    result=est.objective(expand(x),data,model,nodes,jac)
    return (result[0],result[1][:-1]) if jac else result

def random_starts(data,model,rng):
    # Marginal initialization with N(0, 0.20^2) perturbation; alpha removed.
    base=est.starts(data,model)[0][:-1]
    return [base+rng.normal(0,.20,len(base)) for _ in range(10)]

def fit_start(data,model,x,deadline=None,heartbeat=None):
    pats=[est.patterns(d) for d in data]; x=np.asarray(x); nodes=61; history=[]
    while True:
        def callback(_):
            if deadline is not None and time.time()>deadline: raise TimeoutError('wall deadline exceeded')
            if heartbeat: heartbeat()
        opt=minimize(objective,x,args=(pats,model,nodes),jac=True,method='L-BFGS-B',callback=callback,
            options=dict(maxiter=3000,maxls=50,ftol=2e-15,gtol=1e-7,maxcor=20))
        high=121 if nodes==61 else nodes*2
        ll=-objective(opt.x,pats,model,nodes,False); ll_high=-objective(opt.x,pats,model,high,False)
        history.append(dict(nodes=nodes,comparison_nodes=high,ll=ll,ll_high=ll_high,difference=abs(ll-ll_high),
            success=bool(opt.success),message=str(opt.message),nit=int(opt.nit)))
        if abs(ll-ll_high)<=1e-6: break
        nodes=high; x=opt.x
    return dict(x=opt.x.tolist(),ll=ll,nodes=nodes,success=bool(opt.success),history=history)

def diagnose(data,model,runs,heartbeat=None):
    best=max(runs,key=lambda r:r['ll']); x=np.asarray(best['x']); nodes=best['nodes']
    pats=[est.patterns(d) for d in data]; fun=lambda a:objective(a,pats,model,nodes,False)
    h=1e-5; eye=np.eye(len(x))*h
    gradient=np.asarray([(fun(x+e)-fun(x-e))/(2*h) for e in eye])
    h=1e-4; eye=np.eye(len(x))*h; f0=fun(x); info=np.zeros((len(x),len(x)))
    for i in range(len(x)):
        info[i,i]=(fun(x+eye[i])-2*f0+fun(x-eye[i]))/h**2
        for j in range(i):
            info[i,j]=info[j,i]=(fun(x+eye[i]+eye[j])-fun(x+eye[i]-eye[j])-fun(x-eye[i]+eye[j])+fun(x-eye[i]-eye[j]))/(4*h*h)
        if heartbeat: heartbeat()
    eigen=np.linalg.eigvalsh(info); scale=np.max(np.abs(eigen))
    wrong=bool(eigen[0]<-1e-6*scale); singular=bool(abs(eigen[0])<=1e-6*scale)
    near=sum(abs(r['ll']-best['ll'])<=1e-4 for r in runs)
    convergence=bool(best['success'] and np.max(np.abs(gradient))<=1e-3 and near>=3)
    p=est.unpack(expand(x),model)
    return dict(best=best,best_start=runs.index(best),parameters={k:np.asarray(v).tolist() for k,v in p.items()},
        all_starts=runs,gradient=gradient.tolist(),gradient_max=float(np.max(np.abs(gradient))),gradient_step=1e-5,
        hessian_step=h,information=info.tolist(),eigenvalues=eigen.tolist(),wrong_curvature=wrong,
        near_singular=singular,attaining_starts=near,convergence=convergence,usable=convergence and not wrong)

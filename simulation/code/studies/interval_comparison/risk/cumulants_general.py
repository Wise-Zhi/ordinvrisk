"""First three unconditional cumulants using conditional independence.

Conditional item moments centered at fixed probit-normal item means reduce
cancellation; adding their sum back recovers the true unconditional mean.
Normal latent: GH doubling. Skew: integrate 2 phi(u) Phi(4u), eta=(u-m)/s.
"""
import math
import numpy as np
from scipy.special import ndtr, expit
from scipy.integrate import quad_vec

D=4/math.sqrt(17)
LOCATION=D*math.sqrt(2/math.pi)
SCALE=math.sqrt(1-2*D*D/math.pi)

def conditional_moments(lam,tau,theta,alpha,eta,model):
    eta=np.atleast_1d(eta)
    center=ndtr((lam[:,None]*alpha-tau)/np.sqrt(lam*lam+theta)[:,None]).sum(axis=1)
    arg=(eta[:,None,None]*lam[None,:,None]-tau[None,:,:])/np.sqrt(theta)[None,:,None]
    above=expit(arg*math.pi/math.sqrt(3)) if model in ['L','LS'] else ndtr(arg)
    probs=np.diff(np.concatenate([np.zeros((*above.shape[:2],1)),1-above,
                                 np.ones((*above.shape[:2],1))],axis=2),axis=2)
    moments=np.zeros((len(eta),4));moments[:,0]=1
    categories=np.arange(tau.shape[1]+1)
    for j in range(len(lam)):
        item=np.column_stack([np.ones(len(eta))]+[probs[:,j,:]@((categories-center[j])**k) for k in range(1,4)])
        moments=np.column_stack([sum(math.comb(k,l)*moments[:,l]*item[:,k-l] for l in range(k+1)) for k in range(4)])
    return moments[:,1:],float(center.sum())

def convert(raw,center):
    m1,m2,m3=raw
    return np.array([center+m1,m2-m1*m1,m3-3*m2*m1+2*m1**3])

def group(core,lam,tau,theta,alpha,model):
    assert model in ['PN','L','S','LS']
    previous=None;history=[]
    if model in ['PN','L']:
        for nodes in [32,64,128,256,512,1024,2048,4096]:
            x,w=core.quadrature(nodes)
            raw,center=conditional_moments(lam,tau,theta,alpha,x+alpha,model)
            raw=np.array([math.fsum(w*raw[:,k]) for k in range(3)])
            current=convert(raw,center)
            err=None if previous is None else float(np.max(np.abs(current-previous)))
            history.append(dict(nodes=nodes,values=current.tolist(),difference=err))
            if err is not None and err<=1e-10: break
            previous=current
        else: raise ArithmeticError('GH doubling failed 1e-10: '+repr(history))
    else:
        def integrand(u):
            raw,_=conditional_moments(lam,tau,theta,alpha,(u-LOCATION)/SCALE+alpha,model)
            return raw[0]*(2*math.exp(-u*u/2)/math.sqrt(2*math.pi)*ndtr(4*u))
        _,center=conditional_moments(lam,tau,theta,alpha,alpha,model)
        for tol in [1e-10,1e-12,1e-13]:
            raw,bound,info=quad_vec(integrand,-np.inf,np.inf,epsabs=tol,epsrel=1e-14,
                                    norm='max',limit=10000,full_output=True)
            current=convert(raw,center)
            err=None if previous is None else float(np.max(np.abs(current-previous)))
            history.append(dict(epsabs=tol,values=current.tolist(),difference=err,
                                estimated_error=float(bound),status=int(info.status),neval=int(info.neval)))
            if err is not None and err<=1e-10: break
            previous=current
        else: raise ArithmeticError('quad tolerance refinement failed 1e-10: '+repr(history))
    return dict(mean=float(current[0]),variance=float(current[1]),k3=float(current[2]),error=err,history=history)

def condition(core,c,model):
    lam,tau,tr,tf=core.arrays(c)
    return dict(r=group(core,lam,tau,tr,0.,model),f=group(core,lam,tau,tf,c['alpha'],model))

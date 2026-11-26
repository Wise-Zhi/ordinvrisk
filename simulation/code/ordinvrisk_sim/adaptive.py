"""Estimator's independent vectorized posterior-centred M1 integration.

No reference imports. Different implementation from the scalar reference;
analytic scores integrate derivatives of the kernel at fixed quadrature nodes.
"""
import functools
import numpy as np
from scipy.special import log_ndtr,logsumexp

class NumericalFailure(ArithmeticError):
    pass

def kernel(eta,ys,p,focal):
    lam=np.asarray(p['lambda']); tau=np.asarray(p['tau']); J=len(lam)
    sd=np.sqrt(p['theta_f']) if focal else np.ones(J)
    cuts=np.column_stack([np.full(J,-np.inf),tau,np.full(J,np.inf)])
    lo=(cuts[np.arange(J),ys][:,None,:]-eta[:,:,None]*lam)/sd
    hi=(cuts[np.arange(J),ys+1][:,None,:]-eta[:,:,None]*lam)/sd
    upper=np.where(lo>0,log_ndtr(-lo),log_ndtr(hi))
    lower=np.where(lo>0,log_ndtr(-hi),log_ndtr(lo))
    with np.errstate(divide='ignore',invalid='ignore'):
        lp=upper+np.log(-np.expm1(lower-upper))
    left=np.exp(-.5*lo*lo-.5*np.log(2*np.pi)-lp)
    right=np.exp(-.5*hi*hi-.5*np.log(2*np.pi)-lp)
    a=np.where(np.isfinite(lo),lo,0.); b=np.where(np.isfinite(hi),hi,0.)
    score=lam/sd*(left-right)
    mean=p['alpha'] if focal else 0.
    g=lp.sum(axis=2)-.5*(eta-mean)**2-.5*np.log(2*np.pi)
    first=score.sum(axis=2)-(eta-mean)
    second=((lam/sd)**2*(a*left-b*right)-score*score).sum(axis=2)-1.
    if not all(np.isfinite(v).all() for v in [g,first,second,left,right]):
        raise NumericalFailure('nonfinite posterior kernel or derivatives')
    return g,first,second,left,right,a,b

def modes(ys,p,focal):
    n=len(ys); low=np.full(n,-10.); high=np.full(n,10.)
    x=np.full(n,np.clip(p['alpha'] if focal else 0.,-10.,10.))
    for iteration in range(100):
        g,first,second,*_=kernel(x[:,None],ys,p,focal)
        first=first[:,0];second=second[:,0]
        if np.any(second>=0): raise NumericalFailure('posterior second derivative >= 0')
        active=np.abs(first)>1e-10
        if not active.any():
            if np.any(np.abs(x)>=10): raise NumericalFailure('posterior mode at boundary')
            return x,1/np.sqrt(-second),dict(max_residual=float(np.max(abs(first))),
                min_curvature=float(np.min(second)),max_abs_mode=float(np.max(abs(x))),iterations=iteration+1)
        low=np.where(active & (first>0),x,low)
        high=np.where(active & (first<=0),x,high)
        candidate=x-first/second
        candidate=np.where((candidate>low)&(candidate<high),candidate,(low+high)/2)
        if np.any(active & (candidate==x)):
            raise NumericalFailure('posterior Newton stagnation above tolerance')
        x=np.where(active,candidate,x)
    raise NumericalFailure('posterior Newton failed to converge in 100 iterations')

@functools.lru_cache(maxsize=8)
def hermite(k):
    x,w=np.polynomial.hermite.hermgauss(k)
    return x,np.log(w)

def objective(p,data,k,jac=True):
    J,T=np.asarray(p['tau']).shape; value=0.; gradient=np.zeros(J*(T+2)+1)
    hx,hw=hermite(k)
    for focal,(ys,counts) in enumerate(data):
        center,scale,diagnostic=modes(ys,p,bool(focal))
        eta=center[:,None]+np.sqrt(2)*scale[:,None]*hx
        g,_,_,left,right,a,b=kernel(eta,ys,p,bool(focal))
        logmass=g+hw+hx*hx+np.log(np.sqrt(2)*scale)[:,None]
        ll=logsumexp(logmass,axis=1)
        value-=float(counts@ll)
        if not jac: continue
        post=np.exp(logmass-ll[:,None])
        sd=np.sqrt(p['theta_f']) if focal else np.ones(J)
        score=np.zeros((len(ys),len(gradient)))
        score[:,:J]=np.einsum('mq,mqj->mj',post,eta[:,:,None]*np.asarray(p['lambda'])/sd*(left-right))
        # Threshold partials: +phi(upper)/P for y=t, -phi(lower)/P for y=t+1.
        upper=(ys[:,:,None]==np.arange(T))
        lower=(ys[:,:,None]==np.arange(T)+1)
        gt=(np.einsum('mq,mqj,mjt->mjt',post,right/sd,upper)-
            np.einsum('mq,mqj,mjt->mjt',post,left/sd,lower))
        q=np.empty_like(gt);q[:,:,0]=gt.sum(axis=2)
        q[:,:,1:]=np.diff(p['tau'],axis=1)*np.flip(np.cumsum(np.flip(gt[:,:,1:],axis=2),axis=2),axis=2)
        score[:,J:J*(T+1)]=q.reshape(len(ys),-1)
        if focal:
            score[:,J*(T+1):J*(T+2)]=.5*np.einsum('mq,mqj->mj',post,a*left-b*right)
            score[:,-1]=np.einsum('mq,mq->m',post,eta-p['alpha'])
        gradient-=counts@score
    if not np.isfinite(value) or not np.isfinite(gradient).all():
        raise NumericalFailure('nonfinite adaptive likelihood or gradient')
    return (value,gradient) if jac else value

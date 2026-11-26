"""Deterministic Owen T bivariate rectangles and combined-item convolution."""
import math
import numpy as np
from scipy.special import ndtr,owens_t
from scipy.integrate import quad,IntegrationWarning
import warnings

def bvn(h,k,rho):
    h,k=np.broadcast_arrays(np.asarray(h,dtype=float),np.asarray(k,dtype=float))
    out=np.empty(h.shape);finite=np.isfinite(h)&np.isfinite(k)
    out[np.isneginf(h)|np.isneginf(k)]=0.
    m=np.isposinf(h)&~np.isneginf(k);out[m]=ndtr(k[m])
    m=np.isposinf(k)&~np.isneginf(h);out[m]=ndtr(h[m])
    a,b=h[finite],k[finite];v=np.empty(a.shape);s=math.sqrt(1-rho*rho)
    both=(a==0)&(b==0);v[both]=.25+math.asin(rho)/(2*math.pi)
    az=(a==0)&~both;v[az]=.5*ndtr(b[az])+owens_t(b[az],rho/s)
    bz=(b==0)&~both;v[bz]=.5*ndtr(a[bz])+owens_t(a[bz],rho/s)
    m=(a!=0)&(b!=0)
    v[m]=.5*(ndtr(a[m])+ndtr(b[m]))-owens_t(a[m],(b[m]/a[m]-rho)/s)-owens_t(b[m],(a[m]/b[m]-rho)/s)-(1-np.sign(a[m])*np.sign(b[m]))/4
    out[finite]=v
    return out

def joint(lam,tau,theta,eta,rho):
    eta=np.atleast_1d(eta)
    bounds=[np.r_[-np.inf,tau[j],np.inf] for j in range(2)]
    a=(bounds[0][None,:]-eta[:,None]*lam[0])/math.sqrt(theta[0])
    b=(bounds[1][None,:]-eta[:,None]*lam[1])/math.sqrt(theta[1])
    if rho==0: return np.diff(ndtr(a),axis=1)[:,:,None]*np.diff(ndtr(b),axis=1)[:,None,:]
    cdf=bvn(a[:,:,None],b[:,None,:],rho)
    return np.diff(np.diff(cdf,axis=1),axis=2)

def joint_quad(lam,tau,theta,eta,rho):
    a=(np.r_[-np.inf,tau[0],np.inf]-eta*lam[0])/math.sqrt(theta[0])
    b=(np.r_[-np.inf,tau[1],np.inf]-eta*lam[1])/math.sqrt(theta[1])
    out=np.empty((len(a)-1,len(b)-1));errors=[];caught=[]
    for i in range(len(a)-1):
        for j in range(len(b)-1):
            def integrand(x):
                return math.exp(-x*x/2)/math.sqrt(2*math.pi)*(ndtr((b[j+1]-rho*x)/math.sqrt(1-rho*rho))-ndtr((b[j]-rho*x)/math.sqrt(1-rho*rho)))
            with warnings.catch_warnings(record=True) as ws:
                warnings.simplefilter('always',IntegrationWarning)
                out[i,j],error=quad(integrand,a[i],a[i+1],epsabs=1e-14,epsrel=1e-12,limit=200)
            errors.append(error);caught.extend(str(w.message) for w in ws if issubclass(w.category,IntegrationWarning))
    return out,dict(max_error=max(errors),warnings=caught,passed=max(errors)<=1e-12 and not caught)

def conditional(lam,tau,theta,alpha,eta,rho):
    center=ndtr((lam[:,None]*alpha-tau)/np.sqrt(lam*lam+theta)[:,None]).sum(axis=1)
    cats=np.arange(tau.shape[1]+1)
    pair=joint(lam[:2],tau[:2],theta[:2],eta,rho)
    combined=cats[:,None]+cats[None,:]-center[:2].sum()
    moments=np.column_stack([np.ones(len(eta))]+[np.einsum('nij,ij->n',pair,combined**k) for k in range(1,4)])
    for j in range(2,len(lam)):
        bounds=(np.r_[-np.inf,tau[j],np.inf][None,:]-eta[:,None]*lam[j])/math.sqrt(theta[j])
        probs=np.diff(ndtr(bounds),axis=1)
        item=np.column_stack([np.ones(len(eta))]+[probs@((cats-center[j])**k) for k in range(1,4)])
        moments=np.column_stack([sum(math.comb(k,l)*moments[:,l]*item[:,k-l] for l in range(k+1)) for k in range(4)])
    return moments[:,1:],float(center.sum())

def group(core,lam,tau,theta,alpha,rho):
    previous=None;history=[]
    for nodes in [32,64,128,256,512,1024,2048,4096]:
        x,w=core.quadrature(nodes);raw,center=conditional(lam,tau,theta,alpha,x+alpha,rho)
        m1,m2,m3=[math.fsum(w*raw[:,k]) for k in range(3)]
        current=np.array([center+m1,m2-m1*m1,m3-3*m2*m1+2*m1**3])
        error=None if previous is None else float(np.max(np.abs(current-previous)))
        history.append(dict(nodes=nodes,values=current.tolist(),difference=error))
        if error is not None and error<=1e-10: break
        previous=current
    return dict(mean=float(current[0]),variance=float(current[1]),k3=float(current[2]),error=error,history=history,
                converged=bool(error is not None and error<=1e-10))

def condition(core,c,rho):
    lam,tau,tr,tf=core.arrays(c)
    return dict(r=group(core,lam,tau,tr,0.,rho),f=group(core,lam,tau,tf,c['alpha'],rho))

def marginal_joint(core,c,focal,rho):
    lam,tau,tr,tf=core.arrays(c);alpha=c['alpha'] if focal else 0.;theta=tf if focal else tr
    previous=None
    for nodes in [32,64,128,256,512,1024,2048,4096]:
        x,w=core.quadrature(nodes);p=np.einsum('n,nij->ij',w,joint(lam,tau,theta,x+alpha,rho))
        if previous is not None and np.max(np.abs(p-previous))<=1e-12: return p
        previous=p
    raise ArithmeticError('Marginal joint doubling did not converge')

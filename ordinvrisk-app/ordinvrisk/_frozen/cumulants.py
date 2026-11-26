"""Conditional independence + deterministic one-dimensional GH quadrature."""
import math
import numpy as np
from scipy.special import ndtr

def at_nodes(core,lam,tau,theta,alpha,nodes,order):
    x,w=core.quadrature(nodes)
    # Center each item at its exact unconditional mean for numerical stability.
    center=ndtr((lam[:,None]*alpha-tau)/np.sqrt(lam*lam+theta)[:,None]).sum(axis=1)
    above=ndtr(((x+alpha)[:,None,None]*lam[None,:,None]-tau[None,:,:])
               /np.sqrt(theta)[None,:,None])
    probs=np.diff(np.concatenate([np.zeros((*above.shape[:2],1)),1-above,
                                np.ones((*above.shape[:2],1))],axis=2),axis=2)
    # Recurrence M_k(S+Y|eta)=sum_l binom(k,l) M_l(S|eta) M_{k-l}(Y|eta).
    moments=np.zeros((nodes,order+1));moments[:,0]=1.
    categories=np.arange(tau.shape[1]+1)
    for j in range(len(lam)):
        item=np.column_stack([np.ones(nodes)]+[
            probs[:,j,:]@((categories-center[j])**k) for k in range(1,order+1)])
        moments=np.column_stack([sum(math.comb(k,l)*moments[:,l]*item[:,k-l]
                                    for l in range(k+1)) for k in range(order+1)])
    m=np.array([math.fsum(w*moments[:,k]) for k in range(order+1)])
    k3=m[3]-3*m[2]*m[1]+2*m[1]**3
    values=[m[1],m[2]-m[1]**2,k3]
    if order==4:
        values.append(m[4]-4*m[3]*m[1]-3*m[2]**2+12*m[2]*m[1]**2-6*m[1]**4)
    return np.array(values)

def group(core,lam,tau,theta,alpha,order=3):
    previous=None; history=[]
    for nodes in [32,64,128,256,512,1024,2048,4096]:
        current=at_nodes(core,lam,tau,theta,alpha,nodes,order)
        error=None if previous is None else float(np.max(np.abs(current-previous)))
        history.append(dict(nodes=nodes,values=current.tolist(),doubling_error=error))
        if error is not None and error<=1e-10:
            return dict(k3=float(current[2]),k4=float(current[3]) if order==4 else None,
                        mean_residual=float(current[0]),variance=float(current[1]),
                        nodes=nodes,error=error,history=history)
        previous=current
    raise ArithmeticError('cumulant doubling did not reach absolute 1e-10: '+repr(history))

def condition(core,c,order=3):
    lam,tau,tr,tf=core.arrays(c)
    return dict(r=group(core,lam,tau,tr,0.,order),
                f=group(core,lam,tau,tf,c['alpha'],order))

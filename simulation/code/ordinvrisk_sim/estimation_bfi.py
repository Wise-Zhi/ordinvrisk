"""Marginal ordinal probit likelihood, independent of frozen risk modules."""
import functools
import numpy as np
from scipy.special import ndtr, roots_hermitenorm, logsumexp
from scipy.optimize import minimize

@functools.lru_cache(maxsize=12)
def quadrature(nodes):
    x,w=roots_hermitenorm(nodes)
    return x,w/np.sqrt(2*np.pi)

def pack(p,model='M1'):
    tau=np.asarray(p['tau'])
    q=np.column_stack([tau[:,0],np.log(np.diff(tau,axis=1))])
    pieces=[np.log(p['lambda']),q.ravel()]
    if model!='M0': pieces.append(np.log(p['theta_f']))
    pieces.append([p['alpha']])
    if model=='M2': pieces.append([np.log(p.get('psi',1.))])
    return np.concatenate(pieces)

def unpack(x,model='M1'):
    q=x[5:30].reshape(5,5)
    tau=np.column_stack([q[:,0],q[:,0,None]+np.cumsum(np.exp(q[:,1:]),axis=1)])
    offset=30
    theta=np.ones(5)
    if model!='M0': theta=np.exp(x[30:35]); offset=35
    return dict(**{'lambda':np.exp(x[:5])},tau=tau,theta_f=theta,alpha=x[offset],
                psi=np.exp(x[offset+1]) if model=='M2' else 1.)

def probabilities(p,nodes,focal):
    x,w=quadrature(nodes)
    eta=x*np.sqrt(p.get('psi',1.))+p['alpha'] if focal else x
    theta=p['theta_f'] if focal else np.ones(5)
    z=(np.asarray(p['tau'])[None,:,:]-eta[:,None,None]*np.asarray(p['lambda'])[None,:,None])/np.sqrt(theta)[None,:,None]
    cdf=ndtr(z)
    # Survival differences avoid subtracting CDF values close to one.
    middle=np.where(z[:,:,1:]>0,ndtr(-z[:,:,:-1])-ndtr(-z[:,:,1:]),cdf[:,:,1:]-cdf[:,:,:-1])
    probs=np.concatenate([cdf[:,:,:1],middle,ndtr(-z[:,:,-1:])],axis=2)
    return probs,w,z,eta

def marginal(p,nodes,focal):
    pr,w,_,_=probabilities(p,nodes,focal)
    return np.einsum('q,qjk->jk',w,pr)

def patterns(data):
    return np.unique(np.asarray(data,dtype=int)-1,axis=0,return_counts=True)

def objective(x,data,model,nodes,jac=True):
    p=unpack(x,model)
    value=0.; gradient=np.zeros(len(x))
    for focal,(ys,counts) in enumerate(data):
        probs,w,z,eta=probabilities(p,nodes,bool(focal))
        probs=np.maximum(probs,np.finfo(float).tiny)
        selected=probs[:,np.arange(5)[None,:],ys[:, :]] # q, patterns, items
        lp=np.log(selected).sum(axis=2)+np.log(np.maximum(w,1e-300))[:,None]
        marginal_log=logsumexp(lp,axis=0)
        value-=counts@marginal_log
        if not jac: continue
        posterior=np.exp(lp-marginal_log[None,:])*counts[None,:]
        theta=p['theta_f'] if focal else np.ones(5)
        density=np.exp(-z*z/2)/np.sqrt(2*np.pi)
        # Expected counts at each quadrature node, item, category.
        ec=np.stack([posterior@(ys[:,j,None]==np.arange(6)) for j in range(5)],axis=1)
        score=ec/probs
        # A threshold raises probability in the category below, lowers above.
        gz=(score[:,:,:-1]-score[:,:,1:])*density
        gt=gz.sum(axis=0)/np.sqrt(theta)[:,None]
        gradient[:5]-=(gz*(-eta[:,None,None]*np.asarray(p['lambda'])[None,:,None]/np.sqrt(theta)[None,:,None])).sum(axis=(0,2))
        q=x[5:30].reshape(5,5)
        gq=np.column_stack([gt.sum(axis=1),np.exp(q[:,1:])*np.flip(np.cumsum(np.flip(gt[:,1:],axis=1),axis=1),axis=1)])
        gradient[5:30]-=gq.ravel()
        if focal:
            offset=30 if model=='M0' else 35
            if model!='M0': gradient[30:35]-=(gz*(-.5*z)).sum(axis=(0,2))
            derivative=-np.asarray(p['lambda'])/np.sqrt(theta)
            gradient[offset]-=(gz*derivative[None,:,None]).sum()
            if model=='M2':
                xx,_=quadrature(nodes)
                gradient[offset+1]-=(gz*(.5*np.sqrt(p['psi'])*xx[:,None,None]*derivative[None,:,None])).sum()
    return (float(value),gradient) if jac else float(value)

def starts(data,model):
    # Fixed, data-marginal initialization only; no fitted result used for starts.
    from scipy.special import ndtri
    combined=np.concatenate(data)
    tau=[]
    for j in range(5):
        counts=np.bincount(combined[:,j],minlength=7)[1:7]+.5
        tau.append(ndtri(np.cumsum(counts)[:-1]/counts.sum())*np.sqrt(1+.8**2))
    p=dict(**{'lambda':np.full(5,.8)},tau=np.asarray(tau),theta_f=np.ones(5),alpha=0.,psi=1.)
    base=pack(p,model)
    rng=np.random.Generator(np.random.PCG64(20261161))
    return [base]+[base+rng.normal(0,.20,len(base)) for _ in range(9)]

def fit_start(data,model,index,deadline=None,heartbeat=None):
    import time
    pats=[patterns(d) for d in data]
    x=starts(data,model)[index]
    history=[]; nodes=61
    # 61 versus 121 first, then 121 versus 242, etc.; refit at refined nodes.
    while True:
        def callback(_):
            if deadline is not None and time.time()>deadline: raise TimeoutError('development wall deadline')
            if heartbeat: heartbeat()
        opt=minimize(objective,x,args=(pats,model,nodes),jac=True,method='L-BFGS-B',
            callback=callback,options=dict(maxiter=3000,maxls=50,ftol=2e-15,gtol=1e-7,maxcor=20))
        high=121 if nodes==61 else nodes*2
        ll=-objective(opt.x,pats,model,nodes,False)
        ll_high=-objective(opt.x,pats,model,high,False)
        history.append(dict(nodes=nodes,comparison_nodes=high,ll=ll,ll_high=ll_high,difference=abs(ll-ll_high),
            success=bool(opt.success),message=str(opt.message),nit=int(opt.nit)))
        if abs(ll-ll_high)<=1e-6: break
        nodes=high; x=opt.x
    return dict(x=opt.x.tolist(),ll=ll,nodes=nodes,success=bool(opt.success),history=history)

def central_gradient(x,data,model,nodes,h=1e-5):
    result=[]
    for j in range(len(x)):
        step=np.zeros(len(x)); step[j]=h
        result.append((objective(x+step,data,model,nodes,False)-objective(x-step,data,model,nodes,False))/(2*h))
    return np.asarray(result)

def diagnose(data,model,runs,heartbeat=None):
    best=max(runs,key=lambda row:row['ll'])
    x=np.asarray(best['x']); nodes=best['nodes']; pats=[patterns(d) for d in data]
    gradient=central_gradient(x,pats,model,nodes)
    h=1e-4; n=len(x); eye=np.eye(n)*h
    fun=lambda a:objective(a,pats,model,nodes,False)
    f0=fun(x); info=np.zeros((n,n))
    for i in range(n):
        info[i,i]=(fun(x+eye[i])-2*f0+fun(x-eye[i]))/h**2
        for j in range(i):
            info[i,j]=info[j,i]=(fun(x+eye[i]+eye[j])-fun(x+eye[i]-eye[j])-
                                fun(x-eye[i]+eye[j])+fun(x-eye[i]-eye[j]))/(4*h*h)
        if heartbeat: heartbeat()
    eigen=np.linalg.eigvalsh(info); scale=np.max(np.abs(eigen))
    wrong=bool(eigen[0]<-1e-6*scale)
    singular=bool(abs(eigen[0])<=1e-6*scale)
    near=sum(abs(r['ll']-best['ll'])<=1e-4 for r in runs)
    convergence=best['success'] and float(np.max(np.abs(gradient)))<=1e-3 and near>=3
    p=unpack(x,model)
    physical=lambda a:np.r_[unpack(a,model)['lambda'],unpack(a,model)['tau'].ravel(),
        unpack(a,model)['theta_f'],unpack(a,model)['alpha'],unpack(a,model)['psi']]
    se=None
    if not wrong and not singular:
        jac=np.column_stack([(physical(x+e)-physical(x-e))/(2*h) for e in eye])
        covariance=jac @ np.linalg.inv(info) @ jac.T
        se=np.sqrt(np.maximum(0.,np.diag(covariance))).tolist()
    return dict(best=best,parameters={k:np.asarray(v).tolist() for k,v in p.items()},
        all_starts=runs,gradient=gradient.tolist(),gradient_max=float(np.max(np.abs(gradient))),
        gradient_step=1e-5,hessian_step=h,information=info.tolist(),eigenvalues=eigen.tolist(),
        wrong_curvature=wrong,near_singular=singular,SE=se,attaining_starts=near,
        convergence=bool(convergence),usable=bool(convergence and not wrong))

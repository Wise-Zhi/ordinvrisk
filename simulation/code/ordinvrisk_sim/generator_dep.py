"""Probit-normal generator with local dependence in the second residual."""
import math
import numpy as np
def draws(core,c,rng,n,focal,rho):
    lam,tau,tr,tf=core.arrays(c);theta=tf if focal else tr
    eta=rng.normal(loc=c['alpha'] if focal else 0.,size=(n,1));z=eta-(c['alpha'] if focal else 0.)
    normals=rng.normal(size=(n,c['J']))
    epsilon=normals*np.sqrt(theta)
    epsilon[:,1]=math.sqrt(theta[1])*(rho*normals[:,0]+math.sqrt(1-rho*rho)*normals[:,1])
    latent=eta*lam+epsilon;score=np.zeros((n,c['J']),dtype=np.int16)
    for threshold in tau.T: score+=latent>threshold
    return score.sum(axis=1),score,epsilon
def totals(core,c,rng,n,focal,rho): return draws(core,c,rng,n,focal,rho)[0]
def mc(core,c,seeds,rho):
    nr,nf=c['nr'],round(c['nr']*c['ratio']);counts=dict(Welch=0,pooled=0,zero_equal=0,zero_unequal=0,R=0)
    for start in range(0,len(seeds),50):
        block=seeds[start:start+50];r=np.empty((len(block),nr));f=np.empty((len(block),nf))
        for i,seed in enumerate(block):
            rng=np.random.Generator(np.random.PCG64(seed));r[i]=totals(core,c,rng,nr,False,rho);f[i]=totals(core,c,rng,nf,True,rho)
        test=core.tests(r,f)
        for name in ['Welch','pooled']: counts[name]+=int(test[name].sum())
        for name in ['zero_equal','zero_unequal']: counts[name]+=test[name]
        counts['R']+=len(block)
    return counts

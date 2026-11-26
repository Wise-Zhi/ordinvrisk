"""Variance-matched logistic/probit residuals and skew-normal latent draws.

PN reproduces frozen core RNG call order exactly. Tests remain in frozen core.
"""
import math
import numpy as np

A=4.
D=A/math.sqrt(1+A*A)
LOCATION=D*math.sqrt(2/math.pi)
SCALE=math.sqrt(1-2*D*D/math.pi)
SKEWNESS=((4-math.pi)/2)*LOCATION**3/SCALE**3

def draws(core,c,rng,n,focal,model):
    assert model in ['PN','L','S','LS']
    lam,tau,tr,tf=core.arrays(c)
    alpha=c['alpha'] if focal else 0.
    if model in ['S','LS']:
        u=rng.normal(size=(n,1));v=rng.normal(size=(n,1))
        z=(D*np.abs(u)+math.sqrt(1-D*D)*v-LOCATION)/SCALE
        eta=z+alpha
    else:
        eta=rng.normal(loc=alpha,size=(n,1));z=eta-alpha
    theta=tf if focal else tr
    if model in ['L','LS']:
        epsilon=rng.logistic(size=(n,c['J']))*(math.sqrt(3)/math.pi)*np.sqrt(theta)
    else:
        epsilon=rng.normal(size=(n,c['J']))*np.sqrt(theta)
    latent=eta*lam+epsilon
    score=np.zeros((n,c['J']),dtype=np.int16)
    for threshold in tau.T: score+=latent>threshold
    return score.sum(axis=1),z[:,0],epsilon

def totals(core,c,rng,n,focal,model):
    return draws(core,c,rng,n,focal,model)[0]

def mc(core,c,seeds,model,heartbeat=None):
    nr,nf=c['nr'],round(c['nr']*c['ratio'])
    counts=dict(Welch=0,pooled=0,zero_equal=0,zero_unequal=0,R=0)
    for start in range(0,len(seeds),50):
        block=seeds[start:start+50]
        r,f=np.empty((len(block),nr)),np.empty((len(block),nf))
        for i,seed in enumerate(block):
            rng=np.random.Generator(np.random.PCG64(seed))
            r[i]=totals(core,c,rng,nr,False,model)
            f[i]=totals(core,c,rng,nf,True,model)
        test=core.tests(r,f)
        for name in ['Welch','pooled']: counts[name]+=int(test[name].sum())
        for name in ['zero_equal','zero_unequal']: counts[name]+=test[name]
        counts['R']+=len(block)
        if heartbeat: heartbeat(counts['R'],len(seeds),'MC repetitions')
    return counts

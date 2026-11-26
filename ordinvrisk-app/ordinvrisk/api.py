"""Validation and public adapters; numerical formulas remain in _frozen."""
from collections.abc import Mapping
from threading import RLock
import numpy as np
from ._frozen import risk, core, cumulants_general, calibration, rate, generator

_lock = RLock()  # Frozen rate.PATHS stores the most recent tail diagnostics.

def validate_params(params):
    if not isinstance(params, Mapping):
        raise ValueError('Parameters must be a JSON object.')
    if params.get('link', 'probit') != 'probit':
        raise ValueError('Only the probit link is supported.')
    if params.get('distribution', 'normal') != 'normal' or params.get('psi', 1.) != 1.:
        raise ValueError('The latent distribution must be normal with variance one.')
    try:
        lam=np.asarray(params['lambda'],dtype=float)
        tau=np.asarray(params['tau'],dtype=float)
        tr=np.asarray(params.get('theta_r',np.ones(len(lam))),dtype=float)
        tf=np.asarray(params['theta_f'],dtype=float)
        alpha=np.asarray(params.get('alpha',0.),dtype=float)
    except (KeyError, TypeError, ValueError) as exc:
        raise ValueError('Missing parameter or invalid parameter dimensions: '+str(exc)) from exc
    if lam.ndim!=1 or not len(lam) or tau.ndim!=2 or tau.shape[0]!=len(lam) or tr.shape!=lam.shape or tf.shape!=lam.shape or alpha.ndim!=0:
        raise ValueError('Parameter dimensions do not match the item and response counts.')
    if tau.shape[1]<1:
        raise ValueError('There must be at least two response options (C).')
    if params.get('C',tau.shape[1]+1)!=tau.shape[1]+1:
        raise ValueError('The response count does not match the thresholds.')
    if not all(np.all(np.isfinite(x)) for x in [lam,tau,tr,tf,alpha]):
        raise ValueError('All parameter values must be finite.')
    if np.any(lam<=0):
        raise ValueError('Each loading (lambda) must be greater than zero.')
    if np.any(tr<=0) or np.any(tf<=0):
        raise ValueError('Each residual variance (theta_r and theta_f) must be greater than zero.')
    if np.any(np.diff(tau,axis=1)<=0):
        raise ValueError('Thresholds must be strictly increasing within each item.')
    return {'lambda':lam.tolist(),'tau':tau.tolist(),'theta_r':tr.tolist(),
            'theta_f':tf.tolist(),'alpha':float(alpha),'C':tau.shape[1]+1}

def sample_size(n, name):
    try:
        valid=not isinstance(n,(bool,np.bool_)) and np.isfinite(n) and int(n)==n and n>=2
    except (ValueError,TypeError,OverflowError):
        valid=False
    if not valid:
        raise ValueError(name+' must be a finite integer of at least two.')
    return int(n)

def _arrays(p):
    return [np.asarray(p[k],dtype=float) for k in ['lambda','tau','theta_r','theta_f']]

def total_score_moments(params, group):
    """Exact quadrature mean, variance and third cumulant for scores 1..C.

    group='r' or 'f'; focal moments use supplied alpha (unlike risk functions).
    """
    p=validate_params(params)
    if group not in ['r','f']:
        raise ValueError("group must be 'r' or 'f'")
    lam,tau,tr,tf=_arrays(p)
    result=cumulants_general.group(core,lam,tau,tr if group=='r' else tf,0. if group=='r' else p['alpha'],'PN')
    return dict(mean=result['mean']+len(lam),variance=result['variance'],k3=result['k3'])

def evaluate(params,n_r,n_f):
    """Risk under alpha=0; supplied alpha is retained only by moment/fit APIs."""
    p=validate_params(params)
    nr=sample_size(n_r,'n_r'); nf=sample_size(n_f,'n_f')
    with _lock:
        raw=risk.evaluate_arrays(*_arrays(p),nr,nf,0.)
    return {k:raw[k] for k in ['D_s','D_u','K','original','corrected','D_tol']}

def rejection_rate(params,n_r,n_f,method='corrected'):
    if method not in ['original','corrected']:
        raise ValueError('method must be original or corrected')
    return evaluate(params,n_r,n_f)[method]

def dmacs_scale(params):
    p=validate_params(params)
    adapter=risk.ArrayCore(*_arrays(p))
    with _lock:
        raw=risk.science.dmacs(adapter,dict(alpha=0.,nr=30,ratio=1.))
    return dict(D_s=raw['signed_integral'],D_u=raw['unsigned'])

def calibration_K(D_s,n_r,n_f):
    nr=sample_size(n_r,'n_r'); nf=sample_size(n_f,'n_f')
    if np.ndim(D_s)!=0 or not np.isfinite(D_s):
        raise ValueError('D_s must be a finite scalar')
    with _lock:
        return calibration.K(rate,float(D_s),nr,nf)

def tolerable_D(n_r,n_f,e):
    nr=sample_size(n_r,'n_r'); nf=sample_size(n_f,'n_f')
    if np.ndim(e)!=0 or not np.isfinite(e) or not .05<e<1:
        raise ValueError('e must be in (0.05, 1)')
    with _lock:
        return calibration.D_tol(rate,nr,nf,float(e))

def mc_check(params,n_r,n_f,R,seed,*,heartbeat=None):
    """Two-sided .05 Welch rejection rate at alpha=0, with 99% Wilson CI.

    Integer/SeedSequence: spawn R independent repeats. A sequence of exactly
    R SeedSequences can reproduce a frozen subtree or a shard of it.
    """
    p=validate_params(params); nr=sample_size(n_r,'n_r'); nf=sample_size(n_f,'n_f')
    if isinstance(R,bool) or not isinstance(R,(int,np.integer)) or R<1:
        raise ValueError('The number of Monte Carlo repeats must be a positive integer.')
    if isinstance(seed,(list,tuple)):
        seeds=seed
        if len(seeds)!=R or not all(isinstance(s,np.random.SeedSequence) for s in seeds):
            raise ValueError('The seed sequence length must equal R.')
    else:
        parent=seed if isinstance(seed,np.random.SeedSequence) else np.random.SeedSequence(seed)
        seeds=parent.spawn(int(R))
    # Residual-unit normalization expresses arbitrary theta_r through frozen draw.
    lam,tau,tr,tf=_arrays(p)
    normalized={'lambda':lam/np.sqrt(tr),'tau':tau/np.sqrt(tr)[:,None],
                'theta_f':tf/tr,'alpha':0.,'psi':1.}
    rejected=0
    for start in range(0,R,50):
        block=seeds[start:start+50]
        reference=np.empty((len(block),nr)); focal=np.empty((len(block),nf))
        for i,s in enumerate(block):
            rng=np.random.Generator(np.random.PCG64(s))
            reference[i]=generator.draw(normalized,rng,nr,False).sum(axis=1)
            focal[i]=generator.draw(normalized,rng,nf,True).sum(axis=1)
        rejected+=int(core.tests(reference,focal)['Welch'].sum())
        if heartbeat: heartbeat(min(start+50,R),R)
    return dict(rejected=rejected,R=int(R),rate=rejected/R,interval=core.wilson(rejected,R),confidence=.99,
                target='alpha=0; two-sided Welch; significance=.05')

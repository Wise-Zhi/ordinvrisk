"""Validation and public adapters; numerical formulas remain in _frozen."""
from collections.abc import Mapping
import math
from threading import RLock
import numpy as np
from ._frozen import (
    risk, core, cumulants, corrected, cumulants_general,
    calibration, rate, generator, pooled as pooled_mod,
)

_lock = RLock()  # Frozen rate.PATHS stores the most recent tail diagnostics.
_D_U_NOTE = 'D_u is not uniquely defined when focal latent variance psi != 1.'

def validate_params(params):
    if not isinstance(params, Mapping):
        raise ValueError('Parameters must be a JSON object.')
    if params.get('link', 'probit') != 'probit':
        raise ValueError('Only the probit link is supported.')
    if params.get('distribution', 'normal') != 'normal':
        raise ValueError('The latent distribution must be normal.')
    psi_raw = params.get('psi', 1.)
    if isinstance(psi_raw, (bool, np.bool_)):
        raise ValueError('psi must be a finite positive scalar.')
    try:
        psi = np.asarray(psi_raw, dtype=float)
    except (TypeError, ValueError) as exc:
        raise ValueError('psi must be a finite positive scalar.') from exc
    if psi.ndim != 0 or not np.isfinite(psi) or float(psi) <= 0.:
        raise ValueError('psi must be a finite positive scalar.')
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
            'theta_f':tf.tolist(),'alpha':float(alpha),'psi':float(psi),'C':tau.shape[1]+1}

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

    group='r' or 'f'; focal moments use supplied alpha (unlike risk functions)
    and optional focal latent variance psi (default 1).
    """
    p=validate_params(params)
    if group not in ['r','f']:
        raise ValueError("group must be 'r' or 'f'")
    lam,tau,tr,tf=_arrays(p)
    if group=='r' or p['psi']==1.:
        result=cumulants_general.group(core,lam,tau,tr if group=='r' else tf,0. if group=='r' else p['alpha'],'PN')
    else:
        s=math.sqrt(p['psi'])
        result=cumulants_general.group(core,lam*s,tau,tf,p['alpha']/s,'PN')
    return dict(mean=result['mean']+len(lam),variance=result['variance'],k3=result['k3'])

def evaluate(params,n_r,n_f):
    """Risk under alpha=0; supplied alpha is retained only by moment/fit APIs.

    Accepts optional focal latent variance params['psi'] > 0 (default 1).
    When psi != 1, focal loadings are scaled by sqrt(psi), D_u is None, and
    D_u_note explains that D_u has no unique definition.
    """
    p=validate_params(params)
    nr=sample_size(n_r,'n_r'); nf=sample_size(n_f,'n_f')
    if p['psi']==1.:
        with _lock:
            raw=risk.evaluate_arrays(*_arrays(p),nr,nf,0.)
        return {k:raw[k] for k in ['D_s','D_u','K','original','corrected','D_tol']}
    lam,tau,tr,tf=_arrays(p)
    lam_f=lam*math.sqrt(p['psi'])
    with _lock:
        try:
            mr,vr,_,_=core.group_moments(lam,tau,tr,0.)
            mf,vf,_,_=core.group_moments(lam_f,tau,tf,0.)
            kr=cumulants.group(core,lam,tau,tr,0.,order=3)['k3']
            kf=cumulants.group(core,lam_f,tau,tf,0.,order=3)['k3']
            orig=core.rates_from_moments(mr,vr,mf,vf,nr,nf)
            corr=corrected.tails(core,mr,vr,kr,mf,vf,kf,nr,nf)
            ds=(mf-mr)/math.sqrt((vr+vf)/2.)
            k_val=calibration.K(rate,ds,nr,nf)
            d_tol=calibration.D_tol(rate,nr,nf,.10)
        finally:
            core._rate.PATHS.clear()
    return {
        'D_s':ds,
        'D_u':None,
        'D_u_note':_D_U_NOTE,
        'K':k_val,
        'original':orig['rates']['Welch'],
        'corrected':corr['rate'],
        'D_tol':d_tol,
    }

def rejection_rate(params,n_r,n_f,method='corrected'):
    if method not in ['original','corrected']:
        raise ValueError('method must be original or corrected')
    return evaluate(params,n_r,n_f)[method]

def pooled_risk(params,n_r,n_f):
    """Approximate two-sided .05 pooled-variance t rejection rate.

    Returns a dictionary with keys:
      - original: equal-variance noncentral-t approximation;
      - rescaled: variance-rescaled Satterthwaite normal approximation
        (recommended);
      - edgeworth: rescaled approximation plus Q_1 and Q_2 Edgeworth terms
        (for reference only);
      - h: variance scale factor sqrt(v_p / v);
      - df_effective: Satterthwaite effective degrees of freedom.

    Accepts optional focal latent variance params['psi'] > 0 (default 1).
    """
    p=validate_params(params)
    nr=sample_size(n_r,'n_r'); nf=sample_size(n_f,'n_f')
    lam,tau,tr,tf=_arrays(p)
    alpha=p['alpha']
    if p['psi']==1.:
        lam_f=lam
        alpha_f=alpha
    else:
        s=math.sqrt(p['psi'])
        lam_f=lam*s
        alpha_f=alpha/s
    with _lock:
        try:
            mr,vr,_,_=core.group_moments(lam,tau,tr,0.)
            mf,vf,_,_=core.group_moments(lam_f,tau,tf,alpha_f)
            r_m4=pooled_mod.std_cumulants_group(core,lam,tau,tr,0.,vr)
            f_m4=pooled_mod.std_cumulants_group(core,lam_f,tau,tf,alpha_f,vf)
            ev=pooled_mod.evaluate_from_cumulants(
                core,mr,vr,r_m4['k3'],r_m4['k4'],
                mf,vf,f_m4['k3'],f_m4['k4'],nr,nf,candidate='ii')
            return {
                'original':float(ev['original_rate']),
                'rescaled':float(ev['normal_rate']),
                'edgeworth':float(ev['rate']),
                'h':float(ev['k']),
                'df_effective':float(ev['df_eff']),
            }
        finally:
            core._rate.PATHS.clear()

def dmacs_scale(params):
    p=validate_params(params)
    if p['psi']==1.:
        adapter=risk.ArrayCore(*_arrays(p))
        with _lock:
            raw=risk.science.dmacs(adapter,dict(alpha=0.,nr=30,ratio=1.))
        return dict(D_s=raw['signed_integral'],D_u=raw['unsigned'])
    lam,tau,tr,tf=_arrays(p)
    lam_f=lam*math.sqrt(p['psi'])
    mr,vr,_,_=core.group_moments(lam,tau,tr,0.)
    mf,vf,_,_=core.group_moments(lam_f,tau,tf,0.)
    return dict(D_s=(mf-mr)/math.sqrt((vr+vf)/2.),D_u=None,D_u_note=_D_U_NOTE)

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
    Accepts optional focal latent variance params['psi'] > 0 (default 1).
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
                'theta_f':tf/tr,'alpha':0.,'psi':p['psi']}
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

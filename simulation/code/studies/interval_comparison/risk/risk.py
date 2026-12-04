"""Array adapter around unchanged prior and prior scientific functions."""
import importlib.util
from pathlib import Path
import numpy as np

def local(name):
    spec=importlib.util.spec_from_file_location('prior_risk_'+name,Path(__file__).resolve().parent/(name+'.py'))
    m=importlib.util.module_from_spec(spec); spec.loader.exec_module(m); return m

core=local('core'); science=local('science'); corrected=local('corrected')
cumulants=local('cumulants'); general=local('cumulants_general'); calibration=local('calibration'); rate=local('rate')

class ArrayCore:
    quadrature=staticmethod(core.quadrature)
    conditional=staticmethod(core.conditional)
    group_moments=staticmethod(core.group_moments)
    rates_from_moments=staticmethod(core.rates_from_moments)
    _rate=core._rate
    def __init__(self,lam,tau,tr,tf): self.parameters=tuple(np.asarray(a,dtype=float) for a in [lam,tau,tr,tf])
    def arrays(self,c): return self.parameters
    def analytic(self,c):
        lam,tau,tr,tf=self.arrays(c)
        mr,vr,er,kr=core.group_moments(lam,tau,tr,0.)
        mf,vf,ef,kf=core.group_moments(lam,tau,tf,c['alpha'])
        out=core.rates_from_moments(mr,vr,mf,vf,c['nr'],round(c['nr']*c['ratio']))
        out.update(mean_r=mr,var_r=vr,mean_f=mf,var_f=vf,quadrature_error=max(er,ef),nodes=max(kr,kf))
        return out

def evaluate_arrays(lam,tau,tr,tf,nr,nf,alpha=0.):
    adapter=ArrayCore(lam,tau,tr,tf)
    c=dict(alpha=alpha,nr=nr,ratio=nf/nr)
    d=science.dmacs(adapter,c)
    # calibration.evaluate asserts alpha=0; its component functions are reused.
    a=d['analytic']; moment=cumulants.condition(adapter,c,order=3)
    corr=corrected.tails(adapter,a['mean_r'],a['var_r'],moment['r']['k3'],a['mean_f'],a['var_f'],moment['f']['k3'],nr,nf)
    return dict(D_s=d['signed_integral'],D_u=d['unsigned'],K=calibration.K(rate,d['signed_integral'],nr,nf),
        original=a['rates']['Welch'],corrected=corr['rate'],D_tol=calibration.D_tol(rate,nr,nf,.10),
        r=dict(mean=a['mean_r']+len(lam),variance=a['var_r'],k3=moment['r']['k3']),
        f=dict(mean=a['mean_f']+len(lam),variance=a['var_f'],k3=moment['f']['k3']),
        quadrature=d,correction=corr)

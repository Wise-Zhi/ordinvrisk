"""Descriptive Wald and likelihood-ratio statistics for latent mean comparison."""
import math
from scipy.stats import norm, chi2

def compute(alpha,se,ll_free,ll_zero,observed_difference,usable=True,near_singular=False):
    direction='none' if alpha==0 or observed_difference==0 else ('same' if alpha*observed_difference>0 else 'opposite')
    out=dict(alpha=alpha,SE=se,direction=direction,wald_status='unavailable',wald_z=None,wald_p=None,
             LR_status='unavailable',LR=None,LR_p=None,df=1,note='')
    if not usable:
        out['note']='unconstrained or constrained model failed convergence/curvature rules'; return out
    available=isinstance(se,(int,float)) and math.isfinite(se) and se>0 and not near_singular
    if available:
        z=alpha/se
        out.update(wald_status='available',wald_z=z,wald_p=float(2*norm.sf(abs(z))))
    difference=ll_free-ll_zero
    if difference < -1e-6:
        out.update(LR_status='invalid',note='constrained log-likelihood exceeded unconstrained by > 1e-6'); return out
    if difference<0:
        out['note']='log-likelihood difference in [-1e-6, 0); LR clamped to 0'
    lr=2*max(0.,difference)
    out.update(LR_status='available',LR=lr)
    if available: out['LR_p']=float(chi2.sf(lr,1))
    else: out['note']+='; SE unavailable or observed information near singular'
    return out

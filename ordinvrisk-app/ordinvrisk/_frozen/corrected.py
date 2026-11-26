"""Candidate i: nct baseline plus first-order Welch Edgeworth correction.

Local alternatives (fixed noncentrality); no random-df correction.
No fitted constants. See derivation.md. Inputs are population cumulants.
"""
import math
from scipy.stats import norm, t

def cdf_correction(x, delta, a):
    z = x-delta
    return float(a*(1-z*z+3*x*z)*norm.pdf(z)/6)

def tails(core, mr, vr, k3r, mf, vf, k3f, nr, nf):
    base = core.rates_from_moments(mr,vr,mf,vf,nr,nf)
    v = vr/nr+vf/nf
    if v == 0:
        return dict(rate=base['rates']['Welch'],original_rate=base['rates']['Welch'],
                    upper=float(mf>mr),lower=float(mf<mr),a=0.,clipped=False)
    delta = (mf-mr)/math.sqrt(v)
    df = base['dfs']['Welch']
    critical = float(t.ppf(.975,df))
    # Use exactly the stable frozen baseline tail implementation, including A.
    path = core._rate.PATHS[-2]  # Welch precedes pooled in frozen core.
    upper0 = path['upper']['value']
    lower0 = path['lower']['value']
    a = (k3f/nf**2-k3r/nr**2)/v**1.5
    du = -cdf_correction(critical,delta,a)
    dl = cdf_correction(-critical,delta,a)
    upper,lower = upper0+du,lower0+dl
    # Define tail clipping, then cap their sum. Required before freezing.
    u,l = min(1.,max(0.,upper)),min(1.,max(0.,lower))
    rate = min(1.,u+l)
    if not all(math.isfinite(x) for x in [rate,u,l,a]):
        raise ArithmeticError('nonfinite corrected probability')
    return dict(rate=rate,original_rate=base['rates']['Welch'],upper=u,lower=l,
                original_upper=upper0,original_lower=lower0,
                upper_correction=du,lower_correction=dl,a=a,df=df,nc=delta,
                critical=critical,clipped=bool(u!=upper or l!=lower or rate!=u+l))

def analytic(core,cumulants,c):
    base=core.analytic(c)
    moment=cumulants.condition(core,c,order=3)
    result=tails(core,base['mean_r'],base['var_r'],moment['r']['k3'],
                 base['mean_f'],base['var_f'],moment['f']['k3'],
                 c['nr'],round(c['nr']*c['ratio']))
    return dict(original=base,corrected=result,cumulants=moment)

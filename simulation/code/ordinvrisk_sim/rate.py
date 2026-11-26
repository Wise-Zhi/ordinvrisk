"""Two-sided noncentral-t tail survival formula with integral fallback."""
import numpy as np
from scipy.integrate import quad
from scipy.special import ndtr
from scipy.stats import nct, chi2

PATHS = []

def integral_a(c, df, m):
    lo, hi = chi2.ppf([1e-15, 1-1e-15], df)
    value, error = quad(lambda v: ndtr(m-c*np.sqrt(v/df))*chi2.pdf(v,df),
                        lo, hi, epsabs=1e-13, epsrel=1e-10, limit=500)
    return float(value), float(error)

def two_sided_rate(c, df, nc):
    cs, dfs, ncs = np.broadcast_arrays(c, df, nc)
    upper = np.asarray(nct.sf(cs, dfs, ncs)).copy()
    lower = np.asarray(nct.sf(cs, dfs, -ncs)).copy()
    for index in np.ndindex(cs.shape):
        record = dict(c=float(cs[index]), df=float(dfs[index]), nc=float(ncs[index]))
        for name, values, sign in [('upper',upper,1), ('lower',lower,-1)]:
            v = float(values[index])
            detail = dict(path='sf', error=None)
            if not np.isfinite(v) or not 0<=v<=1:
                v, error = integral_a(float(cs[index]),float(dfs[index]),sign*float(ncs[index]))
                values[index] = v
                detail = dict(path='A', error=error)
            detail['value'] = v
            record[name] = detail
        PATHS.append(record)
    result = upper+lower
    return float(result) if result.ndim==0 else result

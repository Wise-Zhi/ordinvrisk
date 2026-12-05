"""Calibrated risk, its inverse boundary and an informative-condition comparator."""
import math
import traceback
from scipy.stats import t
from scipy.optimize import brentq

def K(rate,D,nr,nf):
    df=nr+nf-2
    return float(rate.two_sided_rate(t.ppf(.975,df),df,D*math.sqrt(nr*nf/(nr+nf))))

def D_tol(rate,nr,nf,e):
    return float(brentq(lambda D:K(rate,D,nr,nf)-e,0,20,xtol=1e-12))

def compare(core,k,count,R):
    lo,hi=core.wilson(count,R)
    informative=not lo<=.10<=hi
    return dict(interval=[lo,hi],informative=informative,
                consistent=bool((k>.10)==(count/R>.10)) if informative else None,
                mc=count/R)

def evaluate(core,science,rate,corrected,cumulants,c):
    assert c['alpha']==0
    row=dict(D_s=None,D_u=None,K=None,original=None,corrected=None,pooled=None,
             signed_error=None,quadrature_error=None,eligible=False,errors={})
    try:
        d=science.dmacs(core,c)
        row.update(D_s=d['signed_integral'],D_u=d['unsigned'],
                   signed_error=abs(d['signed']-d['signed_integral']),
                   quadrature_error=d['quadrature_error'],nodes=d['nodes'])
        row['K']=K(rate,row['D_s'],c['nr'],round(c['nr']*c['ratio']))
        row['eligible']=(all(math.isfinite(row[k]) for k in ['D_s','K'])
                         and row['signed_error']<=1e-9 and row['quadrature_error']<=1e-10)
        a=d['analytic']
    except Exception:
        row['errors']['dmacs_or_K']=traceback.format_exc()
        a=None
    try:
        if a is None:a=core.analytic(c)
        row.update(original=a['rates']['Welch'],pooled=a['rates']['pooled'])
        if not all(math.isfinite(row[k]) for k in ['original','pooled']):
            raise ArithmeticError('nonfinite original')
    except Exception:
        row['errors']['original']=traceback.format_exc();row['original']=row['pooled']=None
    try:
        v=corrected.analytic(core,cumulants,c)['corrected']['rate']
        if not math.isfinite(v):raise ArithmeticError('nonfinite corrected')
        row['corrected']=v
    except Exception:
        row['errors']['corrected']=traceback.format_exc()
    return row

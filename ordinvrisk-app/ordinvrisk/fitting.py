"""Data handling and unchanged ten-start M1 estimation."""
from concurrent.futures import ThreadPoolExecutor
import json
import os
from pathlib import Path
import subprocess
import sys
import tempfile
import numpy as np
import pandas as pd
from .api import evaluate, sample_size, _lock
from ._frozen import core, estimation as est, numerical

def prepare_data(data,items,group,*,reference=None,reverse=(),keying=None,categories=6):
    if len(items)!=5 or categories!=6:
        raise ValueError('Data fitting is validated only for five items, six response options and two groups.')
    if len(set(items))!=5 or group in items:
        raise ValueError('Select five different item columns, excluding the group column.')
    df=pd.read_csv(data) if isinstance(data,(str,Path)) else data.copy()
    missing=[c for c in [*items,group] if c not in df.columns]
    if missing:
        raise ValueError('CSV missing required columns: '+', '.join(missing))
    if df[group].isna().any():
        raise ValueError('The group column must not contain missing values.')
    labels=list(pd.unique(df[group]))
    if len(labels)!=2:
        raise ValueError('The group column must identify exactly two groups.')
    if reference is None:
        reference=sorted(labels,key=str)[0]
    # UI CSV column values are strings, pandas may parse numeric labels.
    matches=[v for v in labels if str(v)==str(reference)]
    if len(matches)!=1:
        raise ValueError('The reference group is absent from the group column.')
    reference=matches[0]; focal=next(v for v in labels if v!=reference)
    clean=df.dropna(subset=items).copy()
    try:
        values=clean[items].to_numpy(dtype=float,copy=True)
    except (ValueError,TypeError) as exc:
        raise ValueError('Item responses must be integers.') from exc
    if not np.all(np.isfinite(values)):
        raise ValueError('Item responses must be finite.')
    if np.any(values!=np.floor(values)):
        raise ValueError('Item responses must be integers.')
    if np.any((values<1)|(values>categories)):
        raise ValueError('Item responses must be between one and the response count (1..C).')
    reversals=set(reverse)
    if keying is not None:
        dictionary=pd.read_csv(keying,index_col=0) if isinstance(keying,(str,Path)) else keying
        if 'Keying' not in dictionary.columns or any(i not in dictionary.index for i in items):
            raise ValueError('The scoring dictionary is missing an item or the Keying column.')
        if not dictionary.loc[items,'Keying'].isin([-1,1]).all():
            raise ValueError('Dictionary Keying values must be -1 or 1.')
        reversals.update(i for i in items if dictionary.loc[i,'Keying']==-1)
    if not reversals.issubset(items):
        raise ValueError('Reverse-scored items must also be selected as item columns.')
    for j,item in enumerate(items):
        if item in reversals: values[:,j]=categories+1-values[:,j]
    groups=[values[clean[group].to_numpy()==label].astype(int) for label in [reference,focal]]
    if any(len(g)<2 for g in groups):
        raise ValueError('A group has fewer than two people after removing incomplete responses.')
    return groups,dict(nr=len(groups[0]),nf=len(groups[1]),reference=str(reference),focal=str(focal),
                       dropped=len(df)-len(clean),reverse=sorted(reversals),items=list(items),categories=categories)

def _fit_all(data,*,workers=None,work_dir=None,heartbeat=None,deadline=None):
    """Independent hidden subprocesses; no multiprocessing queues or pipes."""
    workers=min(10,os.cpu_count() or 1) if workers is None else max(1,int(workers))
    base=Path(work_dir or os.environ.get('ORDINVRISK_WORKDIR') or os.path.join(tempfile.gettempdir(),'ordinvrisk_work'))
    base.mkdir(parents=True,exist_ok=True)
    folder=Path(tempfile.mkdtemp(prefix='fit-',dir=base))
    payload=dict(data=[g.tolist() for g in data],deadline=deadline)
    source=folder/'input.json'; source.write_text(json.dumps(payload),encoding='utf-8')
    env=os.environ.copy()
    for name in ['OPENBLAS_NUM_THREADS','OMP_NUM_THREADS','MKL_NUM_THREADS','NUMEXPR_NUM_THREADS','VECLIB_MAXIMUM_THREADS']:
        env[name]='1'
    env['PYTHONDONTWRITEBYTECODE']='1'
    pkg_path=str(Path(__file__).resolve().parents[1])
    old_pp=env.get('PYTHONPATH','')
    env['PYTHONPATH']=pkg_path+os.pathsep+old_pp if old_pp else pkg_path
    def one(i):
        output=folder/f'start_{i}.json'
        with (folder/f'start_{i}.log').open('w',encoding='utf-8') as log:
            flags=(subprocess.CREATE_NO_WINDOW|subprocess.BELOW_NORMAL_PRIORITY_CLASS) if os.name=='nt' else 0
            process=subprocess.Popen([sys.executable,'-B','-m','ordinvrisk._worker',str(source),str(output),str(i)],
                                     env=env,stdout=log,stderr=log,creationflags=flags)
            remaining=None if deadline is None else max(.01,deadline-__import__('time').time())
            try: code=process.wait(timeout=remaining)
            except subprocess.TimeoutExpired:
                process.terminate(); process.wait(); raise TimeoutError('The calculation reached its time limit.')
        if code:
            raise RuntimeError('Estimation worker failed. See '+str(folder/f'start_{i}.log'))
        return json.loads(output.read_text(encoding='utf-8'))
    try:
        with ThreadPoolExecutor(max_workers=workers) as executor:
            runs=list(executor.map(one,range(10)))
    finally:
        try:
            source.unlink(missing_ok=True)
        except OSError:
            pass
    result=est.diagnose(data,'M1',runs,heartbeat=heartbeat)
    result['work_dir']=str(folder)
    return result

def fit_m1(data,items,group,*,reference=None,reverse=(),keying=None,categories=6,workers=None,work_dir=None,heartbeat=None,deadline=None):
    """Fit only validated J=5 C=6 M1. Failed fits never contain risk values."""
    groups,meta=prepare_data(data,items,group,reference=reference,reverse=reverse,keying=keying,categories=categories)
    diagnosis=_fit_all(groups,workers=workers,work_dir=work_dir,heartbeat=heartbeat,deadline=deadline)
    if not diagnosis['convergence'] or diagnosis['wrong_curvature'] or not diagnosis['usable']:
        return dict(status='Estimation failed',reason='The fit did not meet the required convergence or curvature checks.',diagnosis=diagnosis,**meta)
    params={**diagnosis['parameters'],'theta_r':[1.]*5}
    return dict(status='Available',diagnosis=diagnosis,params=params,risk=evaluate(params,meta['nr'],meta['nf']),**meta)

def _truncate_du_interval(result):
    """Truncate the Wald lower bound for D_u at 0 since D_u >= 0."""
    if result.get('label')=='Available' and 'outputs' in result and 'D_u' in result['outputs']:
        ci=result['outputs']['D_u']['interval']
        result['outputs']['D_u']['interval']=[max(0.,float(ci[0])),float(ci[1])]
    return result

def risk_interval_delta(fit,n_r=None,n_f=None):
    """Delta-method intervals for approximations, excluding misspecification error.

    The lower bound of the Wald interval for D_u is truncated at 0 because D_u >= 0.
    """
    if fit.get('status')!='Available':
        return dict(label='Unavailable',reason='Estimation failed; risk and intervals are unavailable.')
    d=fit['diagnosis']
    if not d.get('convergence') or not d.get('usable') or d.get('wrong_curvature'):
        return dict(label='Unavailable',reason='Estimation failed the convergence or curvature checks.')
    if d.get('near_singular'):
        return dict(label='Unavailable',reason='The information matrix is nearly singular; the interval is unavailable.')
    nr=sample_size(fit['nr'] if n_r is None else n_r,'n_r')
    nf=sample_size(fit['nf'] if n_f is None else n_f,'n_f')
    with _lock:
        try:
            res=numerical.delta(d,nr,nf)
        finally:
            core._rate.PATHS.clear()
    return _truncate_du_interval(res)

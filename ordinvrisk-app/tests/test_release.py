"""Input error contracts and accepted numerical examples."""
import copy
import numpy as np
import pandas as pd
import pytest
from ordinvrisk import validate_params, evaluate, prepare_data, fit_m1, risk_interval_delta

@pytest.fixture
def params():
    return {'lambda':[.6]*5, 'tau':[[-1.8,-.9,-.2,.5,1.3]]*5,
            'theta_r':[1.]*5, 'theta_f':[.5,.7,.9,1.2,1.5], 'alpha':0.}

@pytest.mark.parametrize('field,value,message', [
    ('lambda',[0]*5,'lambda'), ('lambda',[-1]*5,'lambda'),
    ('tau',[[0,0]]*5,'strictly increasing'), ('theta_r',[0]*5,'theta'),
    ('theta_f',[-1]*5,'theta'), ('tau',[[]]*5,'C'),
    ('theta_f',[1,2],'count'), ('lambda',[float('nan')]*5,'finite'),
    ('tau',[[float('inf')]]*5,'finite'), ('alpha',float('inf'),'finite'),
    ('link','logit','probit'), ('distribution','skew','normal'),
    ('psi',0,'psi'), ('psi',-1,'psi'), ('psi',float('nan'),'psi'), ('psi',float('inf'),'psi'), ('C',3,'count'),
])
def test_invalid_parameters(params, field, value, message):
    p=copy.deepcopy(params); p[field]=value
    with pytest.raises(ValueError, match=message): validate_params(p)

@pytest.mark.parametrize('n', [0,1,1.5,float('nan'),float('inf')])
def test_bad_sample_size(params,n):
    with pytest.raises(ValueError, match='n_'): evaluate(params,n,30)

def frame():
    d=pd.DataFrame({f'A{i}':[1,2,3,4] for i in range(1,6)})
    d['gender']=[1,1,2,2]
    return d

@pytest.mark.parametrize('case,message', [
    ('missing','missing required columns'), ('fraction','integers'), ('range','1..C'),
    ('groups','exactly two groups'), ('small','fewer than two'), ('infinite','finite'),
    ('missing_group','group column'), ('four_items','validated only'), ('C','validated only'),
])
def test_invalid_csv(case,message):
    d=frame(); items=[f'A{i}' for i in range(1,6)]; C=6
    if case=='missing': d=d.drop(columns='A1')
    elif case=='fraction': d['A1']=[1,2,3,1.5]
    elif case=='range': d.loc[0,'A1']=7
    elif case=='groups': d['gender']=[1,2,3,3]
    elif case=='small': d['gender']=[1,2,2,2]
    elif case=='infinite': d['A1']=[1,2,3,float('inf')]
    elif case=='missing_group': d['gender']=[1,1,2,None]
    elif case=='four_items': items=items[:4]
    elif case=='C': C=5
    with pytest.raises(ValueError,match=message): prepare_data(d,items,'gender',categories=C)

def test_keying_reference_missing():
    d=frame(); d.loc[0,'A1']=np.nan
    # With only one remaining reference subject this must fail explicitly.
    with pytest.raises(ValueError,match='fewer than two'): prepare_data(d,list(d.columns[:5]),'gender')
    d=frame()
    groups,meta=prepare_data(d,list(d.columns[:5]),'gender',reference=2,reverse=['A1'])
    assert groups[0][:,0].tolist()==[4,3]
    assert groups[1][:,0].tolist()==[6,5]
    assert meta['nr']==meta['nf']==2

def test_fit_failure_blocks_risk(params,monkeypatch):
    import ordinvrisk.fitting as fitting
    monkeypatch.setattr(fitting,'_fit_all',lambda *a,**k: {'convergence':False,'usable':False,'wrong_curvature':False,'near_singular':False})
    result=fit_m1(frame(),list(frame().columns[:5]),'gender')
    assert result['status']=='Estimation failed'
    assert 'risk' not in result
    assert risk_interval_delta(result)['label']=='Unavailable'
    monkeypatch.setattr(fitting,'_fit_all',lambda *a,**k: {'convergence':True,'usable':False,'wrong_curvature':True,'near_singular':False})
    assert fit_m1(frame(),list(frame().columns[:5]),'gender')['status']=='Estimation failed'

def test_singular_delta_has_reason():
    d={'convergence':True,'usable':True,'wrong_curvature':False,'near_singular':True}
    result=risk_interval_delta({'status':'Available','diagnosis':d,'nr':30,'nf':30})
    assert result['label']=='Unavailable' and result['reason']

@pytest.mark.parametrize('kind',['singular','negative'])
def test_delta_bad_information_is_unavailable(params,kind):
    from ordinvrisk._numerics import estimation
    matrix=np.zeros((36,36)) if kind=='singular' else -np.eye(36)
    d={'convergence':True,'usable':True,'wrong_curvature':False,'near_singular':False,
       'parameters':params,'information':matrix.tolist(),'best':{'x':estimation.pack(params).tolist()}}
    result=risk_interval_delta({'status':'Available','diagnosis':d,'nr':30,'nf':30})
    assert result['label']=='Unavailable' and result['reason']

from pathlib import Path
import hashlib
import json
import os
import math


def risk_dicts_close(actual, expected, abs_tol=1e-12, rel_tol=1e-10):
    if not isinstance(actual, dict) or not isinstance(expected, dict):
        return False
    if set(actual.keys()) != set(expected.keys()):
        return False
    for key in expected:
        x = actual[key]
        r = expected[key]
        if isinstance(x, bool) or isinstance(r, bool):
            if type(x) is not type(r) or x != r:
                return False
            continue
        if isinstance(x, str) or isinstance(r, str):
            if type(x) is not type(r) or x != r:
                return False
            continue
        if not isinstance(x, (int, float)) or not isinstance(r, (int, float)):
            return False
        xf = float(x)
        rf = float(r)
        if math.isnan(xf) or math.isnan(rf):
            if not (math.isnan(xf) and math.isnan(rf)):
                return False
            continue
        if math.isinf(xf) or math.isinf(rf):
            if not (math.isinf(xf) and math.isinf(rf) and xf == rf):
                return False
            continue
        diff = abs(xf - rf)
        if not (diff <= abs_tol or diff <= rel_tol * abs(rf)):
            return False
    return True


EXPECTED = {'parameters_json': {'D_s': 0.0013863407906315238, 'D_u': 0.00712253480206204, 'K': 0.05000724397349061, 'original': 0.05000720843610977, 'corrected': 0.05001830173991732, 'D_tol': 0.11372821615968147}, 'readme_parameters': {'D_s': 0.0013863407906315238, 'D_u': 0.00712253480206204, 'K': 0.05000724397349061, 'original': 0.05000720843610977, 'corrected': 0.05001830173991732, 'D_tol': 0.11372821615968147}}
EXPECTED_CSV_RISK = {'D_s': -0.027905272338566756, 'D_u': 0.03466070061189139, 'K': 0.10493215377989491, 'original': 0.10496715314290293, 'corrected': 0.10659455104318853, 'D_tol': 0.026649668233464967}
CSV_SHA256 = {'bfi.csv': 'ea75e4ac9544e7f6517b570c4fa6b55619e4f74e1d4907f8d99d4caa61dc0317', 'bfi_dictionary.csv': '9e962ba17595a547979fe06bde47c7f73e905a5b58ff1f5da3a6f480cc2f3fa5'}


@pytest.mark.parametrize('example', ['parameters_json', 'readme_parameters'])
def test_documented_parameter_risk(example, params):
    nr, nf = 100, 50
    if example == 'parameters_json':
        path = Path(__file__).resolve().parents[1] / 'examples' / 'parameters.json'
        wrapped = json.loads(path.read_text(encoding='utf-8'))
        params, nr, nf = wrapped['params'], wrapped['n_r'], wrapped['n_f']
    actual = evaluate(params, nr, nf)
    assert risk_dicts_close({k: actual[k] for k in EXPECTED[example]}, EXPECTED[example])
    assert 'baseline' in actual and 'delta_risk' in actual and 'diagnostics' in actual


def test_documented_csv_risk(tmp_path):
    location = os.environ.get('ORDINVRISK_EXAMPLE_DATA')
    if not location:
        pytest.skip('Set ORDINVRISK_EXAMPLE_DATA to the directory containing the two README CSV inputs.')
    inputs = {name: Path(location) / name for name in CSV_SHA256}
    for name, path in inputs.items():
        assert hashlib.sha256(path.read_bytes()).hexdigest() == CSV_SHA256[name]
    data = pd.read_csv(inputs['bfi.csv'], index_col=0)
    fit = fit_m1(data, ['A1', 'A2', 'A3', 'A4', 'A5'], 'gender',
                 reference=1, keying=inputs['bfi_dictionary.csv'], work_dir=tmp_path)
    assert risk_dicts_close({k: fit['risk'][k] for k in EXPECTED_CSV_RISK}, EXPECTED_CSV_RISK)

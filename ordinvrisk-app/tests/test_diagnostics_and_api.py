"""Unit tests for alpha invariance, diagnostics, baseline, edge cases, and conversions."""
import copy
import math
import numpy as np
import pytest
import ordinvrisk as ov
from ordinvrisk import (
    evaluate,
    pooled_risk,
    mc_check,
    tolerable_D,
    calibration_K,
    dmacs_scale,
    params_from_standardized,
)
from ordinvrisk._numerics import core
from ordinvrisk.fitting import _truncate_du_interval


@pytest.fixture
def base_params():
    return {
        'lambda': [0.7, 0.6, 0.8, 0.5, 0.75],
        'tau': [[-1.5, -0.5, 0.4, 1.3]] * 5,
        'theta_r': [1.0] * 5,
        'theta_f': [1.8, 1.4, 1.0, 0.8, 1.2],
        'alpha': 0.0,
    }


def test_alpha_ignored_in_risk_and_mc(base_params):
    p0 = copy.deepcopy(base_params)
    p0['alpha'] = 0.0
    ev0 = evaluate(p0, 80, 50)
    pr0 = pooled_risk(p0, 80, 50)
    mc0 = mc_check(p0, 80, 50, R=200, seed=20261127)
    for alpha in (0.5, -1.0):
        pa = copy.deepcopy(base_params)
        pa['alpha'] = alpha
        assert evaluate(pa, 80, 50) == ev0
        assert pooled_risk(pa, 80, 50) == pr0
        assert mc_check(pa, 80, 50, R=200, seed=20261127) == mc0
    # Also check psi != 1
    p_psi0 = copy.deepcopy(base_params)
    p_psi0['psi'] = 1.4
    p_psi0['alpha'] = 0.0
    pr_psi0 = pooled_risk(p_psi0, 80, 50)
    for alpha in (0.5, -1.0):
        pa = copy.deepcopy(p_psi0)
        pa['alpha'] = alpha
        assert pooled_risk(pa, 80, 50) == pr_psi0


def test_pooled_risk_rescaled_independent_of_edgeworth(base_params, monkeypatch):
    from ordinvrisk import api as api_mod
    normal = pooled_risk(base_params, 120, 60)

    def boom(*args, **kwargs):
        raise ArithmeticError('simulated Edgeworth failure')

    monkeypatch.setattr(api_mod.pooled_mod, 'std_cumulants_group', boom)
    degraded = pooled_risk(base_params, 120, 60)
    assert math.isnan(degraded['edgeworth'])
    assert isinstance(degraded.get('edgeworth_note'), str) and len(degraded['edgeworth_note']) > 0
    for k in ('original', 'rescaled', 'h', 'df_effective'):
        assert degraded[k] == normal[k]


def test_tolerable_D_boundary():
    assert tolerable_D(100, 100, 0.05) == 0.0
    for bad in (0.049, 1.0):
        with pytest.raises(ValueError, match=r'e must be in \[0\.05, 1\)'):
            tolerable_D(100, 100, bad)


def test_du_interval_lower_bound_truncated():
    raw = {
        'label': 'Available',
        'outputs': {
            'D_u': {'point': 0.005, 'se': 0.02, 'se_logit': None, 'interval': [-0.0342, 0.0442]},
            'D_s': {'point': -0.005, 'se': 0.02, 'se_logit': None, 'interval': [-0.0442, 0.0342]},
        },
    }
    out = _truncate_du_interval(copy.deepcopy(raw))
    assert out['outputs']['D_u']['interval'][0] == 0.0
    assert out['outputs']['D_u']['interval'][1] == 0.0442
    assert out['outputs']['D_s']['interval'] == [-0.0442, 0.0342]


def test_mc_check_zero_variance_counts():
    p = {
        'lambda': [0.6],
        'tau': [[3.0]],
        'theta_r': [1.0],
        'theta_f': [1.0],
        'alpha': 0.0,
        'psi': 1.0,
    }
    res = mc_check(p, 30, 15, R=2000, seed=20261127)
    assert 'zero_equal' in res and 'zero_unequal' in res
    assert res['zero_equal'] >= 0 and res['zero_unequal'] >= 0
    assert (res['zero_equal'] > 0) or (res['zero_unequal'] > 0)


def test_paths_cleared_after_calls_and_exceptions(base_params, monkeypatch):
    evaluate(base_params, 50, 50)
    assert len(core._rate.PATHS) == 0
    dmacs_scale(base_params)
    assert len(core._rate.PATHS) == 0
    calibration_K(0.1, 50, 50)
    assert len(core._rate.PATHS) == 0
    tolerable_D(50, 50, 0.10)
    assert len(core._rate.PATHS) == 0
    pooled_risk(base_params, 50, 50)
    assert len(core._rate.PATHS) == 0

    from ordinvrisk import api as api_mod

    def fail_after_paths(*args, **kwargs):
        core._rate.PATHS.append({'dummy': True})
        raise RuntimeError('forced error mid-calculation')

    monkeypatch.setattr(api_mod.risk, 'evaluate_arrays', fail_after_paths)
    with pytest.raises(RuntimeError, match='forced error'):
        evaluate(base_params, 50, 50)
    assert len(core._rate.PATHS) == 0


def test_diagnostics_sparse_and_degenerate():
    p3 = {'lambda': [0.6], 'tau': [[3.0]], 'theta_r': [1.0], 'theta_f': [1.0], 'alpha': 0.0, 'psi': 1.0}
    res3 = evaluate(p3, 30, 15)
    diag = res3['diagnostics']
    assert diag['clipped'] is True
    assert diag['in_validated_range'] is False
    assert isinstance(diag['warning'], str) and len(diag['warning']) > 0
    assert any(s.startswith('J=1') for s in diag['out_of_range'])

    p40 = {'lambda': [0.6], 'tau': [[40.0]], 'theta_r': [1.0], 'theta_f': [1.0], 'alpha': 0.0, 'psi': 1.0}
    with pytest.raises(ValueError, match='The sum-score variance is zero or not finite; risk is undefined.'):
        evaluate(p40, 30, 15)


def test_baseline_and_delta_risk(base_params):
    ev = evaluate(base_params, 100, 80)
    p_base = copy.deepcopy(base_params)
    p_base['theta_f'] = list(p_base['theta_r'])
    ev_base = evaluate(p_base, 100, 80)
    assert ev['baseline'] == ev_base['corrected']
    assert ev['delta_risk'] == ev['corrected'] - ev['baseline']

    p_psi = copy.deepcopy(base_params)
    p_psi['psi'] = 1.5
    ev_psi = evaluate(p_psi, 100, 80)
    p_psi_base = copy.deepcopy(p_psi)
    p_psi_base['theta_f'] = list(p_psi_base['theta_r'])
    ev_psi_base = evaluate(p_psi_base, 100, 80)
    assert ev_psi['baseline'] == ev_psi_base['corrected']
    assert ev_psi['delta_risk'] == ev_psi['corrected'] - ev_psi['baseline']


def test_params_from_standardized():
    sl = [0.6, 0.8]
    th = [[-0.8, 0.4], [-0.6, 0.6]]
    tratio = [1.5, 0.7]
    out = params_from_standardized(sl, th, tratio, psi=1.25)
    # 0.6 / sqrt(1 - 0.36) = 0.6 / 0.8 = 0.75; 0.8 / 0.6 = 4/3
    assert abs(out['lambda'][0] - 0.75) <= 1e-12
    assert abs(out['lambda'][1] - (4.0 / 3.0)) <= 1e-12
    assert abs(out['tau'][0][0] - (-1.0)) <= 1e-12
    assert abs(out['tau'][0][1] - 0.5) <= 1e-12
    assert abs(out['tau'][1][0] - (-1.0)) <= 1e-12
    assert abs(out['tau'][1][1] - 1.0) <= 1e-12
    assert out['theta_r'] == [1.0, 1.0]
    assert out['theta_f'] == tratio
    assert out['psi'] == 1.25

    for bad_sl in ([0.0, 0.5], [-0.2, 0.5], [1.0, 0.5], [1.2, 0.5]):
        with pytest.raises(ValueError):
            params_from_standardized(bad_sl, th, tratio)

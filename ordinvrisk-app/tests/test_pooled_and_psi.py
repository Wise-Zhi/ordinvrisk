"""Unit tests for pooled_risk and focal latent variance psi."""
import copy
import math
import pytest
from ordinvrisk import (
    validate_params,
    total_score_moments,
    evaluate,
    pooled_risk,
    dmacs_scale,
    mc_check,
)


@pytest.fixture
def base_params():
    return {
        'lambda': [0.7, 0.6, 0.8, 0.5, 0.75],
        'tau': [[-1.5, -0.5, 0.4, 1.3]] * 5,
        'theta_r': [1.0] * 5,
        'theta_f': [1.8, 1.4, 1.0, 0.8, 1.2],
        'alpha': 0.0,
    }


def test_pooled_risk_keys_and_values(base_params):
    res = pooled_risk(base_params, 120, 60)
    numeric_keys = {'original', 'rescaled', 'edgeworth', 'h', 'df_effective'}
    assert set(res) == numeric_keys | {'diagnostics'}
    assert {'E_min', 'failure_flag', 'in_validated_range', 'warning'} <= res['diagnostics'].keys()
    for k in numeric_keys:
        v = res[k]
        assert isinstance(v, float) and math.isfinite(v), k
    assert 0.0 <= res['original'] <= 1.0
    assert 0.0 <= res['rescaled'] <= 1.0
    assert 0.0 <= res['edgeworth'] <= 1.0
    assert res['h'] > 0.0
    assert res['df_effective'] > 0.0


def test_psi_default_equals_one(base_params):
    p1 = copy.deepcopy(base_params)
    p1['psi'] = 1.0
    assert evaluate(base_params, 100, 80) == evaluate(p1, 100, 80)
    assert pooled_risk(base_params, 100, 80) == pooled_risk(p1, 100, 80)
    assert total_score_moments(base_params, 'r') == total_score_moments(p1, 'r')
    assert total_score_moments(base_params, 'f') == total_score_moments(p1, 'f')
    assert 'D_u_note' not in evaluate(base_params, 100, 80)
    assert 'D_u_note' not in evaluate(p1, 100, 80)


@pytest.mark.parametrize('bad_psi', [0, 0.0, -1, -0.5, float('nan'), float('inf'), float('-inf'), True])
def test_invalid_psi_rejected(base_params, bad_psi):
    p = copy.deepcopy(base_params)
    p['psi'] = bad_psi
    with pytest.raises(ValueError):
        validate_params(p)
    with pytest.raises(ValueError):
        evaluate(p, 50, 50)
    with pytest.raises(ValueError):
        pooled_risk(p, 50, 50)
    with pytest.raises(ValueError):
        total_score_moments(p, 'f')
    with pytest.raises(ValueError):
        mc_check(p, 50, 50, R=5, seed=1)


def test_psi_neq_one_d_u_and_scaling(base_params):
    p = copy.deepcopy(base_params)
    p['psi'] = 1.44
    ev = evaluate(p, 100, 80)
    assert ev['D_u'] is None
    assert isinstance(ev.get('D_u_note'), str) and len(ev['D_u_note']) > 0
    dm = dmacs_scale(p)
    assert dm['D_u'] is None
    assert isinstance(dm.get('D_u_note'), str) and len(dm['D_u_note']) > 0
    assert abs(dm['D_s'] - ev['D_s']) <= 1e-12

    # Focal moments with psi=1.44 match psi=1 with lambda scaled by sqrt(1.44)=1.2
    p_scaled = copy.deepcopy(base_params)
    p_scaled['lambda'] = [x * 1.2 for x in base_params['lambda']]
    m_psi = total_score_moments(p, 'f')
    m_scl = total_score_moments(p_scaled, 'f')
    for k in ('mean', 'variance', 'k3'):
        assert abs(m_psi[k] - m_scl[k]) <= 1e-12


def test_mc_check_with_psi(base_params):
    p = copy.deepcopy(base_params)
    p['psi'] = 1.3
    out = mc_check(p, 40, 30, R=20, seed=123)
    assert out['R'] == 20
    assert 0 <= out['rejected'] <= 20
    assert 0.0 <= out['rate'] <= 1.0

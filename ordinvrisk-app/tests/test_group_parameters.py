import math

import numpy as np
import pytest
from scipy.stats import norm

import ordinvrisk as risk
from ordinvrisk.api import core, generator


def parameters():
    return {'lambda': [.7], 'tau': [[-.9, -.3, .4, 1.2]],
            'theta_r': [1.], 'theta_f': [1.2]}


@pytest.mark.parametrize(('key', 'value', 'message'), [
    ('lambda_f', [], 'reference dimensions'),
    ('lambda_f', [[.7]], 'reference dimensions'),
    ('lambda_f', ['bad'], 'reference dimensions'),
    ('lambda_f', [0], 'greater than zero'),
    ('lambda_f', [-1], 'greater than zero'),
    ('lambda_f', [math.inf], 'finite'),
    ('tau_f', [[1.]], 'reference dimensions'),
    ('tau_f', [-.9, -.3, .4, 1.2], 'reference dimensions'),
    ('tau_f', [['bad', 0, 1, 2]], 'reference dimensions'),
    ('tau_f', [[-1., 0., math.nan, 2.]], 'finite'),
    ('tau_f', [[-1., 0., 0., 2.]], 'strictly increasing'),
    ('tau_f', [[-1., 1., 0., 2.]], 'strictly increasing'),
])
def test_focal_validation(key, value, message):
    with pytest.raises(ValueError, match=message) as err:
        risk.validate_params({**parameters(), key: value})
    assert 'Focal' in str(err.value) and key in str(err.value)


def moments(lam, tau, theta, psi):
    shape = math.sqrt(psi * lam**2 + theta)
    probabilities = np.diff([0, *norm.cdf(np.asarray(tau) / shape), 1])
    scores = np.arange(1, len(tau) + 2)
    mean = float(probabilities @ scores)
    delta = scores - mean
    return mean, float(probabilities @ delta**2), float(probabilities @ delta**3)


@pytest.mark.parametrize('configuration', ['loadings', 'thresholds', 'both', 'psi'])
@pytest.mark.parametrize('function', ['total_score_moments', 'evaluate', 'pooled_risk'])
def test_public_group_calculations(configuration, function):
    p = parameters()
    if configuration != 'thresholds':
        p['lambda_f'] = [1.4]
    if configuration != 'loadings':
        p['tau_f'] = [[-.5, .1, .8, 1.6]]
    if configuration == 'psi':
        p['psi'] = 1.44
    numbers = (40, 65)
    r = moments(p['lambda'][0], p['tau'][0], p['theta_r'][0], 1.)
    f = moments(p.get('lambda_f', p['lambda'])[0], p.get('tau_f', p['tau'])[0],
                p['theta_f'][0], p.get('psi', 1.))
    nr, nf = numbers
    expected_ds = (f[0] - r[0]) / math.sqrt((r[1] + f[1]) / 2)
    expected_h = math.sqrt(((nr - 1) * r[1] + (nf - 1) * f[1]) / (nr + nf - 2)
                           * (1/nr + 1/nf) / (r[1]/nr + f[1]/nf))
    if function == 'total_score_moments':
        for key, expected in zip(('mean', 'variance', 'k3'), f):
            assert risk.total_score_moments(p, 'f')[key] == pytest.approx(expected, abs=1e-10, rel=0)
    elif function == 'evaluate':
        ev = risk.evaluate(p, *numbers)
        assert ev['D_s'] == pytest.approx(expected_ds, abs=1e-10, rel=0)
        assert ev['D_u'] is None and ev['D_u_note']
        assert risk.dmacs_scale(p)['D_s'] == pytest.approx(expected_ds, abs=1e-10, rel=0)
        assert risk.rejection_rate(p, *numbers) == ev['corrected']
    else:
        assert risk.pooled_risk(p, *numbers)['h'] == pytest.approx(expected_h, abs=1e-10, rel=0)


@pytest.mark.parametrize('key', ['lambda_f', 'tau_f'])
def test_mc_uses_group_parameters(key, monkeypatch):
    p = parameters()
    p[key] = [1.4] if key == 'lambda_f' else [[-.4, .2, .9, 1.7]]
    p['psi'] = 1.44
    nr, nf, repeats, seed = 40, 65, 128, 20261154
    ref_scores, focal_scores = [], []
    reference = {'lambda': p['lambda'], 'tau': p['tau'], 'theta_f': [1.], 'psi': 1., 'alpha': 0.}
    focal = {'lambda': p.get('lambda_f', p['lambda']), 'tau': p.get('tau_f', p['tau']),
             'theta_f': p['theta_f'], 'psi': p['psi'], 'alpha': 0.}
    for child in np.random.SeedSequence(seed).spawn(repeats):
        rng = np.random.Generator(np.random.PCG64(child))
        ref_scores.append(generator.draw(reference, rng, nr, False).sum(axis=1))
        focal_scores.append(generator.draw(focal, rng, nf, True).sum(axis=1))
    expected = core.tests(np.asarray(ref_scores), np.asarray(focal_scores))['Welch'].sum()
    draws = []
    original_draw = generator.draw

    def record(params, rng, size, is_focal):
        draw = original_draw(params, rng, size, is_focal)
        draws.append(draw.sum(axis=1))
        return draw

    monkeypatch.setattr(generator, 'draw', record)
    assert risk.mc_check(p, nr, nf, repeats, seed)['rejected'] == expected
    np.testing.assert_array_equal(draws[::2], ref_scores)
    np.testing.assert_array_equal(draws[1::2], focal_scores)


def test_preset_warnings_check_each_parameter():
    p = parameters()
    p['lambda_f'] = [.8]
    p['tau_f'] = [[-.8, -.2, .5, 1.3]]
    assert 'Preset warning bounds' not in (risk.evaluate(p, 100, 100)['diagnostics']['warning'] or '')
    p['lambda_f'] = [1.0]
    assert 'lambda_f / lambda' in risk.evaluate(p, 100, 100)['diagnostics']['warning']
    p['lambda_f'] = [.8]
    p['tau_f'] = [[-.9, -.3, .4, 1.8]]
    warning = risk.evaluate(p, 100, 100)['diagnostics']['warning']
    assert 'standardized tau_f' in warning and 'mc_check()' in warning

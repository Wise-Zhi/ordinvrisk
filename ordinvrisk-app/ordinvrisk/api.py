"""Validate inputs and expose numerical routines through the public API."""
from collections.abc import Mapping
import functools
import json
import math
from pathlib import Path
from threading import RLock
import numpy as np
from scipy.special import ndtr
from ._numerics import (
    risk, core, cumulants, corrected, cumulants_general,
    calibration, rate, generator, pooled as pooled_mod,
)

_lock = RLock()  # rate.PATHS stores the most recent tail diagnostics.
_D_U_NOTE = 'D_u is not uniquely defined when focal latent variance psi != 1.'
_GROUP_D_U_NOTE = 'Loadings or thresholds differ between groups; D_u is not reported.'
_VAR_MIN = 1e-12
_VAR_ERR = 'The sum-score variance is zero or not finite; risk is undefined.'
_RANGE_WARNING = (
    'Analytic approximation may be inaccurate (tail probability clipped or '
    'input outside the validated range)'
)


@functools.lru_cache(maxsize=1)
def _validated_range():
    path = Path(__file__).resolve().parent / 'validated_range.json'
    return json.loads(path.read_text(encoding='utf-8'))


def validate_params(params):
    if not isinstance(params, Mapping):
        raise ValueError('Parameters must be a JSON object.')
    if params.get('link', 'probit') != 'probit':
        raise ValueError('Only the probit link is supported.')
    if params.get('distribution', 'normal') != 'normal':
        raise ValueError('The latent distribution must be normal.')
    psi_raw = params.get('psi', 1.)
    if isinstance(psi_raw, (bool, np.bool_)):
        raise ValueError('psi must be a finite positive scalar.')
    try:
        psi = np.asarray(psi_raw, dtype=float)
    except (TypeError, ValueError) as exc:
        raise ValueError('psi must be a finite positive scalar.') from exc
    if psi.ndim != 0 or not np.isfinite(psi) or float(psi) <= 0.:
        raise ValueError('psi must be a finite positive scalar.')
    try:
        lam = np.asarray(params['lambda'], dtype=float)
        tau = np.asarray(params['tau'], dtype=float)
        tr = np.asarray(params.get('theta_r', np.ones(len(lam))), dtype=float)
        tf = np.asarray(params['theta_f'], dtype=float)
        alpha = np.asarray(params.get('alpha', 0.), dtype=float)
    except (KeyError, TypeError, ValueError) as exc:
        raise ValueError('Missing parameter or invalid parameter dimensions: ' + str(exc)) from exc
    if (lam.ndim != 1 or not len(lam) or tau.ndim != 2 or tau.shape[0] != len(lam)
            or tr.shape != lam.shape or tf.shape != lam.shape or alpha.ndim != 0):
        raise ValueError('Parameter dimensions do not match the item and response counts.')
    if tau.shape[1] < 1:
        raise ValueError('There must be at least two response options (C).')
    if params.get('C', tau.shape[1] + 1) != tau.shape[1] + 1:
        raise ValueError('The response count does not match the thresholds.')
    if not all(np.all(np.isfinite(x)) for x in [lam, tau, tr, tf, alpha]):
        raise ValueError('All parameter values must be finite.')
    if np.any(lam <= 0):
        raise ValueError('Each loading (lambda) must be greater than zero.')
    if np.any(tr <= 0) or np.any(tf <= 0):
        raise ValueError('Each residual variance (theta_r and theta_f) must be greater than zero.')
    if np.any(np.diff(tau, axis=1) <= 0):
        raise ValueError('Thresholds must be strictly increasing within each item.')
    validated = {'lambda': lam.tolist(), 'tau': tau.tolist(), 'theta_r': tr.tolist(),
                 'theta_f': tf.tolist(), 'alpha': float(alpha), 'psi': float(psi),
                 'C': tau.shape[1] + 1}
    for key, reference in [('lambda_f', lam), ('tau_f', tau)]:
        if key not in params:
            continue
        try:
            focal = np.asarray(params[key], dtype=float)
        except (TypeError, ValueError, OverflowError) as exc:
            raise ValueError(f'Focal {key} must be a numeric array with reference dimensions.') from exc
        if focal.shape != reference.shape:
            raise ValueError(f'Focal {key} must be a numeric array with reference dimensions.')
        if not np.all(np.isfinite(focal)):
            raise ValueError(f'Focal {key} values must be finite.')
        if key == 'lambda_f' and np.any(focal <= 0):
            raise ValueError('Focal loadings (lambda_f) must be greater than zero.')
        if key == 'tau_f' and np.any(np.diff(focal, axis=1) <= 0):
            raise ValueError('Focal thresholds (tau_f) must be strictly increasing within each item.')
        if not np.array_equal(focal, reference):
            validated[key] = focal.tolist()
    return validated


def params_from_standardized(std_loading, thresholds, theta_ratio, psi=1.):
    """Convert delta-parameterized standardized loadings and thresholds to theta scale.

    Reference group has latent variance 1 and total latent response variance 1.
    Conversion: lambda = std_loading / sqrt(1 - std_loading^2),
    tau = thresholds / sqrt(1 - std_loading^2), theta_r = 1, theta_f = theta_ratio.
    psi is the focal latent variance.
    """
    try:
        sl = np.asarray(std_loading, dtype=float)
        th = np.asarray(thresholds, dtype=float)
        tratio = np.asarray(theta_ratio, dtype=float)
    except (TypeError, ValueError) as exc:
        raise ValueError('Invalid standardized parameter input: ' + str(exc)) from exc
    if sl.ndim != 1 or not len(sl):
        raise ValueError('std_loading must be a non-empty one-dimensional sequence.')
    if not np.all(np.isfinite(sl)) or np.any((sl <= 0.) | (sl >= 1.)):
        raise ValueError('Each standardized loading must be strictly between 0 and 1.')
    if th.ndim != 2 or th.shape[0] != len(sl) or th.shape[1] < 1:
        raise ValueError('thresholds must be a J by C-1 array matching std_loading.')
    if tratio.shape != sl.shape:
        raise ValueError('theta_ratio must have the same length as std_loading.')
    scale = 1.0 / np.sqrt(1.0 - sl * sl)
    lam = sl * scale
    tau = th * scale[:, None]
    return validate_params({
        'lambda': lam,
        'tau': tau,
        'theta_r': np.ones(len(sl), dtype=float),
        'theta_f': tratio,
        'alpha': 0.,
        'psi': psi,
    })


def sample_size(n, name):
    try:
        valid = not isinstance(n, (bool, np.bool_)) and np.isfinite(n) and int(n) == n and n >= 2
    except (ValueError, TypeError, OverflowError):
        valid = False
    if not valid:
        raise ValueError(name + ' must be a finite integer of at least two.')
    return int(n)


def _arrays(p):
    return [np.asarray(p[k], dtype=float) for k in ['lambda', 'tau', 'theta_r', 'theta_f']]


def _group_specific(p):
    return 'lambda_f' in p or 'tau_f' in p


def _focal_arrays(p, lam, tau):
    return (np.asarray(p.get('lambda_f', lam), dtype=float),
            np.asarray(p.get('tau_f', tau), dtype=float))


def _group_min_prob(lam, tau, theta):
    sd = np.sqrt(lam * lam + theta)[:, None]
    above = ndtr(-tau / sd)
    cum = np.concatenate([np.zeros((len(lam), 1)), 1.0 - above, np.ones((len(lam), 1))], axis=1)
    return float(np.min(np.diff(cum, axis=1)))


def _min_category_prob(lam, tau, tr, tf, psi=1.0):
    lam_f = lam if psi == 1.0 else lam * math.sqrt(psi)
    return min(_group_min_prob(lam, tau, tr), _group_min_prob(lam_f, tau, tf))


def _build_diagnostics(lam, tau, tr, tf, psi, nr, nf, vr, vf, kr, kf, clipped, focal=None):
    bounds = _validated_range()
    tol = float(bounds.get('tolerance', 1e-9))
    J = int(len(lam))
    C = int(tau.shape[1] + 1)
    ratio = nf / nr
    std_l = lam / np.sqrt(lam * lam + tr)
    th_ratio = tf / tr
    lam_f, tau_f = (lam, tau) if focal is None else focal
    effective_lam_f = lam_f if psi == 1.0 else lam_f * math.sqrt(psi)
    prob_r = _group_min_prob(lam, tau, tr)
    prob_f = _group_min_prob(effective_lam_f, tau_f, tf)
    min_prob = min(prob_r, prob_f)
    e_min = min(nr * prob_r, nf * prob_f)

    out_of_range = []
    j_lo, j_hi = bounds['J']
    if J < j_lo:
        out_of_range.append(f'J={J} < {j_lo}')
    elif J > j_hi:
        out_of_range.append(f'J={J} > {j_hi}')

    c_lo, c_hi = bounds['C']
    if C < c_lo:
        out_of_range.append(f'C={C} < {c_lo}')
    elif C > c_hi:
        out_of_range.append(f'C={C} > {c_hi}')

    nr_lo, nr_hi = bounds['n_r']
    if nr < nr_lo:
        out_of_range.append(f'n_r={nr} < {nr_lo}')
    elif nr > nr_hi:
        out_of_range.append(f'n_r={nr} > {nr_hi}')

    r_lo, r_hi = bounds['sample_size_ratio']
    if ratio < r_lo - tol:
        out_of_range.append(f'sample_size_ratio={ratio:.6g} < {r_lo}')
    elif ratio > r_hi + tol:
        out_of_range.append(f'n_f/n_r={ratio:.6g} > {r_hi:g}: focal group larger than reference group')

    sl_lo, sl_hi = bounds['std_loading']
    if float(np.min(std_l)) < sl_lo - tol:
        out_of_range.append(f'min(std_loading)={float(np.min(std_l)):.6g} < {sl_lo:.6g}')
    if float(np.max(std_l)) > sl_hi + tol:
        out_of_range.append(f'max(std_loading)={float(np.max(std_l)):.6g} > {sl_hi:.6g}')

    tr_lo, tr_hi = bounds['theta_ratio']
    if float(np.min(th_ratio)) < tr_lo - tol:
        out_of_range.append(f'min(theta_ratio)={float(np.min(th_ratio)):.6g} < {tr_lo:.6g}')
    if float(np.max(th_ratio)) > tr_hi + tol:
        out_of_range.append(f'max(theta_ratio)={float(np.max(th_ratio)):.6g} > {tr_hi:.6g}')

    mp_lo = float(bounds['min_category_prob_min'])
    if min_prob < mp_lo - tol:
        out_of_range.append(f'min_category_prob={min_prob:.6g} < {mp_lo:.6g}')

    preset_reasons = []
    if focal is not None:
        preset = bounds['preset_group_specific']
        lo, hi = preset['loading_ratio']
        loading_ratio = lam_f / lam
        if np.any((loading_ratio < lo) | (loading_ratio > hi)):
            preset_reasons.append(f'lambda_f / lambda outside [{lo}, {hi}]')
        threshold_shift = np.abs(tau_f - tau) / np.sqrt(lam * lam + tr)[:, None]
        maximum = preset['standardized_threshold_difference_max']
        if np.any(threshold_shift > maximum):
            preset_reasons.append(f'standardized tau_f difference exceeds {maximum}')
        out_of_range.extend(preset_reasons)
    if psi != 1.0:
        out_of_range.append('psi != 1 (focal latent variance checked only in the empirical example)')
    in_range = len(out_of_range) == 0
    failure_flag = bool(clipped) or e_min < 2
    reasons = []
    if e_min < 2:
        reasons.append('smallest expected category count is below 2')
    if clipped:
        reasons.append('corrected approximation clipped')
    if not in_range and (not preset_reasons or failure_flag or psi != 1.0):
        reasons.append(_RANGE_WARNING)
    if preset_reasons:
        reasons.append('Preset warning bounds for group-specific parameters exceeded ('
                       + '; '.join(preset_reasons) + ')')
    diagnostics = {
        'min_category_prob': float(min_prob),
        'var_r': float(vr),
        'var_f': float(vf),
        'in_validated_range': in_range,
        'out_of_range': out_of_range,
        'warning': '; '.join([*reasons, 'verify with mc_check().']) if reasons else None,
        'E_min': e_min,
        'failure_flag': failure_flag,
    }
    if kr is not None and kf is not None:
        diagnostics['skew_r'] = float(kr / (vr ** 1.5))
        diagnostics['skew_f'] = float(kf / (vf ** 1.5))
    if clipped is not None:
        diagnostics['clipped'] = bool(clipped)
    return diagnostics


def total_score_moments(params, group):
    """Exact quadrature mean, variance and third cumulant for scores 1..C.

    group='r' or 'f'; focal moments use supplied alpha (unlike risk functions)
    and optional focal latent variance psi (default 1).
    """
    p = validate_params(params)
    if group not in ['r', 'f']:
        raise ValueError("group must be 'r' or 'f'")
    lam, tau, tr, tf = _arrays(p)
    if group == 'r':
        result = cumulants_general.group(core, lam, tau, tr, 0., 'PN')
    else:
        lam_f, tau_f = _focal_arrays(p, lam, tau)
        s = math.sqrt(p['psi'])
        effective_lam_f = lam_f if p['psi'] == 1. else lam_f * s
        alpha = p['alpha'] if p['psi'] == 1. else p['alpha'] / s
        result = cumulants_general.group(core, effective_lam_f, tau_f, tf, alpha, 'PN')
    return dict(mean=result['mean'] + len(lam), variance=result['variance'], k3=result['k3'])


def _check_variances(vr, vf):
    if not (math.isfinite(vr) and math.isfinite(vf)) or vr <= _VAR_MIN or vf <= _VAR_MIN:
        raise ValueError(_VAR_ERR)


def evaluate(params, n_r, n_f):
    """Risk under alpha=0; supplied alpha is retained only by moment/fit APIs.

    Accepts optional focal latent variance params['psi'] > 0 (default 1).
    When psi != 1, focal loadings are scaled by sqrt(psi), D_u is None, and
    D_u_note explains that D_u has no unique definition.

    Diagnostics always include E_min, the smallest expected category count
    across items, categories and groups. The stress-test failure_flag is true
    when E_min < 2 or the corrected approximation is clipped.
    in_validated_range independently checks each validation-grid dimension.
    """
    p = validate_params(params)
    nr = sample_size(n_r, 'n_r'); nf = sample_size(n_f, 'n_f')
    lam, tau, tr, tf = _arrays(p)
    group_specific = _group_specific(p)
    if p['psi'] == 1. and not group_specific:
        with _lock:
            try:
                mr, vr, _, _ = core.group_moments(lam, tau, tr, 0.)
                mf, vf, _, _ = core.group_moments(lam, tau, tf, 0.)
                _check_variances(vr, vf)
                raw = risk.evaluate_arrays(lam, tau, tr, tf, nr, nf, 0.)
                base_raw = risk.evaluate_arrays(lam, tau, tr, tr, nr, nf, 0.)
            finally:
                core._rate.PATHS.clear()
        corr = raw['correction']
        diag = _build_diagnostics(
            lam, tau, tr, tf, 1.0, nr, nf,
            raw['r']['variance'], raw['f']['variance'],
            raw['r']['k3'], raw['f']['k3'],
            corr['clipped'],
        )
        baseline = float(base_raw['corrected'])
        out = {k: raw[k] for k in ['D_s', 'D_u', 'K', 'original', 'corrected', 'D_tol']}
        out['baseline'] = baseline
        out['delta_risk'] = float(raw['corrected']) - baseline
        out['diagnostics'] = diag
        return out
    raw_lam_f, tau_f = _focal_arrays(p, lam, tau)
    lam_f = raw_lam_f if p['psi'] == 1. else raw_lam_f * math.sqrt(p['psi'])
    with _lock:
        try:
            mr, vr, _, _ = core.group_moments(lam, tau, tr, 0.)
            mf, vf, _, _ = core.group_moments(lam_f, tau_f, tf, 0.)
            _check_variances(vr, vf)
            kr = cumulants.group(core, lam, tau, tr, 0., order=3)['k3']
            kf = cumulants.group(core, lam_f, tau_f, tf, 0., order=3)['k3']
            orig = core.rates_from_moments(mr, vr, mf, vf, nr, nf)
            corr = corrected.tails(core, mr, vr, kr, mf, vf, kf, nr, nf)
            ds = (mf - mr) / math.sqrt((vr + vf) / 2.)
            k_val = calibration.K(rate, ds, nr, nf)
            d_tol = calibration.D_tol(rate, nr, nf, .10)
            # Retain the focal loadings, thresholds, and latent variance.
            mf_b, vf_b, _, _ = core.group_moments(lam_f, tau_f, tr, 0.)
            _check_variances(vr, vf_b)
            kf_b = cumulants.group(core, lam_f, tau_f, tr, 0., order=3)['k3']
            corr_b = corrected.tails(core, mr, vr, kr, mf_b, vf_b, kf_b, nr, nf)
            baseline = float(corr_b['rate'])
        finally:
            core._rate.PATHS.clear()
    diag = _build_diagnostics(
        lam, tau, tr, tf, p['psi'], nr, nf, vr, vf, kr, kf, corr['clipped'],
        focal=(raw_lam_f, tau_f) if group_specific else None,
    )
    return {
        'D_s': ds,
        'D_u': None,
        'D_u_note': _GROUP_D_U_NOTE if group_specific else _D_U_NOTE,
        'K': k_val,
        'original': orig['rates']['Welch'],
        'corrected': corr['rate'],
        'D_tol': d_tol,
        'baseline': baseline,
        'delta_risk': float(corr['rate']) - baseline,
        'diagnostics': diag,
    }


def rejection_rate(params, n_r, n_f, method='corrected'):
    if method not in ['original', 'corrected']:
        raise ValueError('method must be original or corrected')
    return evaluate(params, n_r, n_f)[method]


def pooled_risk(params, n_r, n_f):
    """Approximate two-sided .05 pooled-variance t rejection rate under alpha=0.

    Returns a dictionary with keys:
      - original: equal-variance noncentral-t approximation;
      - rescaled: variance-rescaled Satterthwaite normal approximation
        (recommended);
      - edgeworth: rescaled approximation plus Q_1 and Q_2 Edgeworth terms
        (for reference only; NaN with edgeworth_note if Edgeworth fails);
      - h: ratio of the pooled-variance standard error to the actual standard
        error of the mean difference;
      - df_effective: Satterthwaite effective degrees of freedom;
      - diagnostics: E_min and the stress-test failure_flag (E_min < 2 or the
        Edgeworth approximation is clipped), with in_validated_range checking
        each validation-grid dimension independently.

    Accepts optional focal latent variance params['psi'] > 0 (default 1).
    Supplied alpha is ignored (set to 0).
    """
    p = validate_params(params)
    nr = sample_size(n_r, 'n_r'); nf = sample_size(n_f, 'n_f')
    lam, tau, tr, tf = _arrays(p)
    raw_lam_f, tau_f = _focal_arrays(p, lam, tau)
    lam_f = raw_lam_f if p['psi'] == 1. else raw_lam_f * math.sqrt(p['psi'])
    with _lock:
        try:
            mr, vr, _, _ = core.group_moments(lam, tau, tr, 0.)
            mf, vf, _, _ = core.group_moments(lam_f, tau_f, tf, 0.)
            _check_variances(vr, vf)
            base = core.rates_from_moments(mr, vr, mf, vf, nr, nf)
            orig_rate = float(base['rates']['pooled'])
            norm_part = pooled_mod.normal_satterthwaite(core, mr, vr, mf, vf, nr, nf)
            rescaled = float(norm_part['rate'])
            h_val = float(norm_part['k'])
            df_eff = float(norm_part['df_eff'])
            edgeworth_note = None
            clipped = None
            try:
                r_m4 = pooled_mod.std_cumulants_group(core, lam, tau, tr, 0., vr)
                f_m4 = pooled_mod.std_cumulants_group(core, lam_f, tau_f, tf, 0., vf)
                ev = pooled_mod.evaluate_from_cumulants(
                    core, mr, vr, r_m4['k3'], r_m4['k4'],
                    mf, vf, f_m4['k3'], f_m4['k4'], nr, nf, candidate='ii')
                edgeworth = float(ev['rate'])
                if not math.isfinite(edgeworth):
                    edgeworth = float('nan')
                    edgeworth_note = 'Edgeworth returned a non-finite rate.'
                else:
                    clipped = ev['clipped']
            except Exception as exc:
                edgeworth = float('nan')
                edgeworth_note = str(exc) or type(exc).__name__
            out = {
                'original': orig_rate,
                'rescaled': rescaled,
                'edgeworth': edgeworth,
                'h': h_val,
                'df_effective': df_eff,
                'diagnostics': _build_diagnostics(
                    lam, tau, tr, tf, p['psi'], nr, nf, vr, vf, None, None, clipped,
                    focal=(raw_lam_f, tau_f) if _group_specific(p) else None,
                ),
            }
            if edgeworth_note is not None:
                out['edgeworth_note'] = edgeworth_note
            return out
        finally:
            core._rate.PATHS.clear()


def dmacs_scale(params):
    p = validate_params(params)
    group_specific = _group_specific(p)
    lam, tau, tr, tf = _arrays(p)
    raw_lam_f, tau_f = _focal_arrays(p, lam, tau)
    lam_f = raw_lam_f if p['psi'] == 1. else raw_lam_f * math.sqrt(p['psi'])
    mr, vr, _, _ = core.group_moments(lam, tau, tr, 0.)
    mf, vf, _, _ = core.group_moments(lam_f, tau_f, tf, 0.)
    _check_variances(vr, vf)
    if p['psi'] == 1. and not group_specific:
        adapter = risk.ArrayCore(lam, tau, tr, tf)
        with _lock:
            try:
                raw = risk.science.dmacs(adapter, dict(alpha=0., nr=30, ratio=1.))
            finally:
                core._rate.PATHS.clear()
        return dict(D_s=raw['signed_integral'], D_u=raw['unsigned'])
    return dict(D_s=(mf - mr) / math.sqrt((vr + vf) / 2.), D_u=None,
                D_u_note=_GROUP_D_U_NOTE if group_specific else _D_U_NOTE)


def calibration_K(D_s, n_r, n_f):
    nr = sample_size(n_r, 'n_r'); nf = sample_size(n_f, 'n_f')
    if isinstance(D_s, (bool, np.bool_)) or np.ndim(D_s) != 0 or not np.isfinite(D_s):
        raise ValueError('D_s must be a finite scalar')
    with _lock:
        try:
            return calibration.K(rate, float(D_s), nr, nf)
        finally:
            core._rate.PATHS.clear()


def tolerable_D(n_r, n_f, e):
    nr = sample_size(n_r, 'n_r'); nf = sample_size(n_f, 'n_f')
    if isinstance(e, (bool, np.bool_)) or np.ndim(e) != 0 or not np.isfinite(e) or not .05 <= e < 1:
        raise ValueError('e must be in [0.05, 1)')
    if float(e) == .05:
        return 0.0
    with _lock:
        try:
            return calibration.D_tol(rate, nr, nf, float(e))
        finally:
            core._rate.PATHS.clear()


def mc_check(params, n_r, n_f, R, seed, *, heartbeat=None):
    """Two-sided .05 Welch rejection rate at alpha=0, with 99% Wilson CI.

    Integer/SeedSequence: spawn R independent repeats. A sequence of exactly
    R SeedSequences sets the stream for each replication, including a shard.
    Accepts optional focal latent variance params['psi'] > 0 (default 1).
    """
    p = validate_params(params); nr = sample_size(n_r, 'n_r'); nf = sample_size(n_f, 'n_f')
    if isinstance(R, bool) or not isinstance(R, (int, np.integer)) or R < 1:
        raise ValueError('The number of Monte Carlo repeats must be a positive integer.')
    if isinstance(seed, (list, tuple)):
        seeds = seed
        if len(seeds) != R or not all(isinstance(s, np.random.SeedSequence) for s in seeds):
            raise ValueError('The seed sequence length must equal R.')
    else:
        parent = seed if isinstance(seed, np.random.SeedSequence) else np.random.SeedSequence(seed)
        seeds = parent.spawn(int(R))
    # Normalize each item by its reference residual standard deviation before drawing responses.
    lam, tau, tr, tf = _arrays(p)
    residual_sd = np.sqrt(tr)
    normalized = {'lambda': lam / residual_sd, 'tau': tau / residual_sd[:, None],
                  'theta_f': tf / tr, 'alpha': 0., 'psi': p['psi']}
    focal_normalized = normalized
    if _group_specific(p):
        lam_f, tau_f = _focal_arrays(p, lam, tau)
        focal_normalized = dict(normalized, **{'lambda': lam_f / residual_sd,
                                              'tau': tau_f / residual_sd[:, None]})
    rejected = 0
    zero_equal = 0
    zero_unequal = 0
    for start in range(0, R, 50):
        block = seeds[start:start + 50]
        reference = np.empty((len(block), nr)); focal = np.empty((len(block), nf))
        for i, s in enumerate(block):
            rng = np.random.Generator(np.random.PCG64(s))
            reference[i] = generator.draw(normalized, rng, nr, False).sum(axis=1)
            focal[i] = generator.draw(focal_normalized, rng, nf, True).sum(axis=1)
        tests_out = core.tests(reference, focal)
        rejected += int(tests_out['Welch'].sum())
        zero_equal += int(tests_out['zero_equal'])
        zero_unequal += int(tests_out['zero_unequal'])
        if heartbeat:
            heartbeat(min(start + 50, R), R)
    return dict(rejected=rejected, R=int(R), rate=rejected / R, interval=core.wilson(rejected, R),
                confidence=.99, zero_equal=zero_equal, zero_unequal=zero_unequal,
                target='alpha=0; two-sided Welch; significance=.05')

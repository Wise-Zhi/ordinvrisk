"""Moment and risk evaluation under free focal latent variance (psi)."""

import math

import numpy as np


def risk(modules, parameters, nr, nf):
    core = modules['t07_core']
    cumulants = modules['t07_cumulants']
    lam = np.asarray(parameters['lambda'])
    tau = np.asarray(parameters['tau'])
    theta_r = np.ones(len(lam))
    theta_f = np.asarray(parameters['theta_f'])
    lam_f = lam * math.sqrt(parameters['psi'])
    groups = []
    for loadings, theta in ((lam, theta_r), (lam_f, theta_f)):
        mean, variance, _, _ = core.group_moments(loadings, tau, theta, 0.)
        cumulant = cumulants.group(core, loadings, tau, theta, 0., order=3)
        groups.append(dict(mean=mean, variance=variance, k3=cumulant['k3']))
    r, f = groups
    # Use zero-based moments to preserve exact tail arithmetic.
    # The additive category offset is common to both groups.
    mr, vr = r['mean'], r['variance']
    mf, vf = f['mean'], f['variance']
    original = core.rates_from_moments(mr, vr, mf, vf, nr, nf)
    corrected = modules['t07_corrected'].tails(
        core, mr, vr, r['k3'], mf, vf, f['k3'], nr, nf
    )
    delta = mf - mr
    ds = delta / math.sqrt((vr + vf) / 2)
    k = modules['t07_calibration'].K(core._rate, ds, nr, nf)
    r['mean'] += len(lam)
    f['mean'] += len(lam)
    return dict(r=r, f=f, delta=delta, D_s=ds, K=k, corrected=corrected['rate'],
                original=original['rates']['Welch'], pooled=original['rates']['pooled'],
                df=original['dfs']['Welch'], ncp=original['ncps']['Welch'])


def regression(actual, reference, scale):
    differences = {}
    for group in ('r', 'f'):
        for field in ('mean', 'variance', 'k3'):
            differences[f'{group}.{field}'] = abs(actual[group][field] - reference[group][field])
    for field in ('original', 'corrected', 'K'):
        differences[field] = abs(actual[field] - reference[field])
    failures = {key: value for key, value in differences.items()
                if not (math.isfinite(value) and value <= 1e-12)}
    if failures:
        raise AssertionError(f'{scale} M1 wrapper regression: {failures}')
    return differences

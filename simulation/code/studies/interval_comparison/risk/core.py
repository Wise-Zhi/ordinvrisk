"""prior candidate: deterministic moments and ordinal Monte Carlo; NOT YET FROZEN."""
import functools
import itertools
import numpy as np
from scipy.special import ndtr, ndtri, roots_hermitenorm
from scipy.stats import t, nct, norm

import importlib.util as _ilu
from pathlib import Path as _Path
_rs = _ilu.spec_from_file_location('prior_rate', (_Path(__file__).resolve().parent/'rate.py').resolve())
_rate = _ilu.module_from_spec(_rs)
_rs.loader.exec_module(_rate)
two_sided_rate = _rate.two_sided_rate


def full_grid():
    out = []
    for C, J in itertools.product([2, 3, 5, 7], [5, 10, 20]):
        for vals in itertools.product([1, round(.3 * J), J],
                [.25, .5, 1.5625, 2.25, 4.], [.64, 1.],
                ['constant', 'arithmetic'], [0., .5, 1., -1.],
                [30, 100, 300, 1000], [1., .5], [0., .2]):
            out.append(dict(C=C, J=J, **dict(zip(
                ['p', 'd', 'theta', 'mode', 'shift', 'nr', 'ratio', 'alpha'], vals))))
    assert len(out) == 46080
    return out


def signature(c):
    return tuple(c[k] for k in ['C', 'J', 'p', 'd', 'theta', 'mode',
                               'shift', 'nr', 'ratio', 'alpha'])


def arrays(c):
    J, C = c['J'], c['C']
    lam = np.full(J, .6) if c['mode'] == 'constant' else np.linspace(.4, .8, J)
    s0 = np.sqrt(lam * lam + c['theta'])
    tau = s0[:, None] * (ndtri(np.arange(1, C) / C)[None, :] + c['shift'])
    if 'thresholds' in c:
        tau = np.tile(np.asarray(c['thresholds']), (J, 1))
    tr = np.full(J, c['theta'])
    tf = tr.copy()
    tf[:c['p']] *= c['d']
    return lam, tau, tr, tf


@functools.lru_cache(maxsize=10)
def quadrature(nodes):
    x, w = roots_hermitenorm(nodes)
    return x, w / np.sqrt(2 * np.pi)


def conditional(lam, tau, theta, eta):
    return ndtr((eta[:, None, None] * lam[None, :, None] - tau[None, :, :])
                / np.sqrt(theta)[None, :, None]).sum(axis=2)


def group_moments(lam, tau, theta, alpha):
    prob_above = ndtr((lam[:, None] * alpha - tau)
                      / np.sqrt(lam * lam + theta)[:, None])
    means = prob_above.sum(axis=1)
    # E[Y^2] = sum_{c=1}^{C-1}(2c-1)P(Y>=c).
    variances = prob_above @ (2 * np.arange(1, tau.shape[1] + 1) - 1) - means**2
    previous = None
    for nodes in [32, 64, 128, 256, 512, 1024, 2048, 4096]:
        x, w = quadrature(nodes)
        cm = conditional(lam, tau, theta, x + alpha)
        cross = cm.T @ (w[:, None] * cm)
        cov = cross - np.outer(means, means)
        var_total = float(variances.sum() + cov.sum() - np.trace(cov))
        # Check all pair integrals AND the accumulated total variance.
        values = np.r_[cross.ravel(), var_total]
        if previous is not None:
            err = float(np.max(np.abs(values - previous)))
            if err <= 1e-10:
                return float(means.sum()), var_total, err, nodes
        previous = values
    raise ArithmeticError('Gauss-Hermite doubling did not reach absolute 1e-10')


def rates_from_moments(mr, vr, mf, vf, nr, nf):
    delta = mf - mr
    se2 = vr / nr + vf / nf
    if se2 == 0:
        return dict(delta=delta, rates=dict(Welch=float(delta != 0), pooled=float(delta != 0)))
    dfw = se2**2 / ((vr / nr)**2 / (nr - 1) + (vf / nf)**2 / (nf - 1))
    vp = ((nr - 1) * vr + (nf - 1) * vf) / (nr + nf - 2)
    specs = {'Welch': (dfw, np.sqrt(se2)),
             'pooled': (nr + nf - 2, np.sqrt(vp * (1 / nr + 1 / nf)))}
    rates, dfs, ncps = {}, {}, {}
    for name, (df, se) in specs.items():
        nc = delta / se
        critical = t.ppf(.975, df)
        rates[name] = float(two_sided_rate(critical, df, nc))
        dfs[name], ncps[name] = float(df), float(nc)
    return dict(delta=float(delta), rates=rates, dfs=dfs, ncps=ncps)


def analytic(c):
    lam, tau, tr, tf = arrays(c)
    mr, vr, er, kr = group_moments(lam, tau, tr, 0.)
    mf, vf, ef, kf = group_moments(lam, tau, tf, c['alpha'])
    out = rates_from_moments(mr, vr, mf, vf, c['nr'], round(c['nr'] * c['ratio']))
    out.update(mean_r=mr, var_r=vr, mean_f=mf, var_f=vf,
               quadrature_error=max(er, ef), nodes=max(kr, kf))
    return out


def tests(r, f):
    nr, nf = r.shape[1], f.shape[1]
    delta = f.mean(axis=1) - r.mean(axis=1)
    vr, vf = r.var(axis=1, ddof=1), f.var(axis=1, ddof=1)
    se2 = vr / nr + vf / nf
    nonzero = se2 > 0
    dfw = np.full(len(r), np.nan)
    dfw[nonzero] = se2[nonzero]**2 / (
        (vr[nonzero] / nr)**2 / (nr - 1) + (vf[nonzero] / nf)**2 / (nf - 1))
    statw = np.zeros(len(r))
    statw[nonzero] = np.abs(delta[nonzero]) / np.sqrt(se2[nonzero])
    vp = ((nr - 1) * vr + (nf - 1) * vf) / (nr + nf - 2)
    statp = np.zeros(len(r))
    statp[nonzero] = np.abs(delta[nonzero]) / np.sqrt(vp[nonzero] * (1 / nr + 1 / nf))
    degenerate_reject = (~nonzero) & (delta != 0)
    return dict(Welch=(nonzero & (statw > t.ppf(.975, dfw))) | degenerate_reject,
                pooled=(nonzero & (statp > t.ppf(.975, nr + nf - 2))) | degenerate_reject,
                zero_equal=int(np.sum((~nonzero) & (delta == 0))),
                zero_unequal=int(np.sum(degenerate_reject)), df_Welch=dfw)


def totals(c, rng, n, focal):
    lam, tau, tr, tf = arrays(c)
    eta = rng.normal(loc=c['alpha'] if focal else 0., size=(n, 1))
    latent = eta * lam + rng.normal(size=(n, c['J'])) * np.sqrt(tf if focal else tr)
    # Avoid a people x items x thresholds temporary.
    result = np.zeros((n, c['J']), dtype=np.int16)
    for threshold in tau.T:
        result += latent > threshold
    return result.sum(axis=1)


def mc(c, seeds, heartbeat=None):
    nr, nf = c['nr'], round(c['nr'] * c['ratio'])
    counts = dict(Welch=0, pooled=0, zero_equal=0, zero_unequal=0, R=0)
    # Each repeat has its own specified SeedSequence, independent of packaging.
    for start in range(0, len(seeds), 50):
        block = seeds[start:start + 50]
        r, f = np.empty((len(block), nr)), np.empty((len(block), nf))
        for i, seed in enumerate(block):
            rng = np.random.Generator(np.random.PCG64(seed))
            r[i] = totals(c, rng, nr, False)
            f[i] = totals(c, rng, nf, True)
        z = tests(r, f)
        for name in ['Welch', 'pooled']:
            counts[name] += int(z[name].sum())
        for name in ['zero_equal', 'zero_unequal']:
            counts[name] += z[name]
        counts['R'] += len(block)
        if heartbeat:
            heartbeat(counts['R'], len(seeds), 'MC repetitions')
    return counts


def wilson(k, n):
    z = norm.ppf(.995)
    p = k / n
    center = (p + z*z / (2*n)) / (1 + z*z/n)
    radius = z * np.sqrt(p * (1-p)/n + z*z/(4*n*n)) / (1 + z*z/n)
    return [float(center - radius), float(center + radius)]


def compare(analytic_rate, k, n):
    lo, hi = wilson(k, n)
    return dict(interval=[lo, hi], inside=bool(lo <= analytic_rate <= hi),
                difference=float(analytic_rate - k/n))

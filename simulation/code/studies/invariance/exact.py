import numpy as np
from scipy.special import gammaln, ndtr, xlogy
from scipy.stats import t


def probabilities(core, lam, tau, theta):
    j, c = len(lam), tau.shape[1] + 1
    previous = None
    for n in (32, 64, 128, 256, 512, 1024, 2048, 4096):
        eta, weights = core.quadrature(n)
        z = (tau[None, :, :] - eta[:, None, None] * lam[None, :, None]) / np.sqrt(theta)[None, :, None]
        cdf = ndtr(z)
        categories = np.diff(np.concatenate((np.zeros((n, j, 1)), cdf, np.ones((n, j, 1))), axis=2), axis=2)
        cond = np.ones((n, 1))
        for item in range(j):
            combined = np.zeros((n, cond.shape[1] + c - 1))
            for k in range(c):
                combined[:, k:k+cond.shape[1]] += cond * categories[:, item, k, None]
            cond = combined
        current = np.matmul(weights, cond)
        if previous is not None:
            error = float(np.max(np.abs(current - previous)))
            if error <= 1e-12:
                return current, n, error
        previous = current
    raise ArithmeticError("Adjacent Gauss–Hermite total-score PMFs did not agree to 1e-12 by 4096 nodes")


def compositions(n, c):
    if c == 1:
        yield (n,)
    else:
        for first in range(n + 1):
            for rest in compositions(n-first, c-1):
                yield (first, *rest)


def enumerate_group(n, prob):
    counts = np.array(list(compositions(n, len(prob))))
    support = np.arange(len(prob))
    sample_sum = np.matmul(counts, support)
    means = sample_sum / n
    # Integer numerator prevents cancellation for samples constant at nonzero scores.
    variances = (n * (np.matmul(counts, support**2)) - sample_sum**2) / (n * (n - 1))
    weight = np.exp(gammaln(n+1) - gammaln(counts+1).sum(axis=1) + xlogy(counts, prob).sum(axis=1))
    mass = float(weight.sum())
    if abs(mass-1) > 1e-10:
        raise ValueError(f"enumerated probability mass differs from 1: n={n}, mass={mass:.17g}")
    return means, variances, weight, mass


def enumerate_pair(nr, nf, pr, pf):
    mr, var_r, wr, mass_r = enumerate_group(nr, pr)
    mf, var_f, wf, mass_f = enumerate_group(nf, pf)
    mass = mass_r * mass_f
    if abs(mass-1) > 1e-10:
        raise ValueError(f"joint enumerated probability mass differs from 1: {mass:.17g}")
    result = dict(Welch=0., pooled=0., zero_equal=0., zero_unequal=0., mass_r=mass_r, mass_f=mass_f,
                  mass=mass, count_pairs=len(mr)*len(mf))
    pooled_crit = t.ppf(.975, nr+nf-2)
    for start in range(0, len(mr), 128):
        sl = slice(start, start+128)
        vr, vf = np.broadcast_arrays(var_r[sl, None], var_f)
        delta = mf - mr[sl, None]
        se2 = vr / nr + vf / nf
        nonzero = se2 > 0
        dfw = np.full_like(se2, np.nan)
        dfw[nonzero] = se2[nonzero]**2 / (
            (vr[nonzero] / nr)**2 / (nr - 1) + (vf[nonzero] / nf)**2 / (nf - 1))
        statw = np.zeros_like(se2)
        statw[nonzero] = np.abs(delta[nonzero]) / np.sqrt(se2[nonzero])
        vp = ((nr - 1) * vr + (nf - 1) * vf) / (nr + nf - 2)
        statp = np.zeros_like(se2)
        statp[nonzero] = np.abs(delta[nonzero]) / np.sqrt(vp[nonzero] * (1 / nr + 1 / nf))
        degenerate_reject = (~nonzero) & (delta != 0)
        w = wr[sl, None] * wf
        result["Welch"] += float(w[(nonzero & (statw > t.ppf(.975, dfw))) | degenerate_reject].sum())
        result["pooled"] += float(w[(nonzero & (statp > pooled_crit)) | degenerate_reject].sum())
        result["zero_equal"] += float(w[(~nonzero) & (delta == 0)].sum())
        result["zero_unequal"] += float(w[degenerate_reject].sum())
    return result


def exact(core, design):
    p = design["params"]
    lam, tau, tr, tf = [np.asarray(p[k]) for k in ("lambda", "tau", "theta_r", "theta_f")]
    pr, kr, er = probabilities(core, lam, tau, tr)
    pf, kf, ef = probabilities(core, lam, tau, tf)
    out = enumerate_pair(design["nr"], design["nf"], pr, pf)
    return dict(out, pmf_r=pr.tolist(), pmf_f=pf.tolist(), nodes_r=kr, nodes_f=kf, error_r=er, error_f=ef)

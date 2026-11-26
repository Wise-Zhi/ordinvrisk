"""Pooled two-sample t-test corrected approximations (candidates i, ii, iii).

No fitted constants; inputs are population cumulants and sample sizes.
Preserves frozen core.py, rate.py, cumulants.py untouched.

Candidates:
  - 'i'  : Satterthwaite normal part + 1st-order skewness Edgeworth correction C1.
           Uses frozen cumulants.py (order=3).
  - 'ii' : Satterthwaite normal part + 1st-order C1 + 2nd-order non-normal
           (skewness^2 + excess kurtosis) Edgeworth correction C2.
           Uses standardized-cumulant GH doubling (order=4, absolute tol 1e-10).
  - 'iii': Exact Beta-nct 1D-quadrature normal part + 1st-order C1.
           Uses frozen cumulants.py (order=3).

Invalid-value & clipping rule:
  - Non-finite tail or rate -> rate=nan; comparator marks outside and |diff|=inf.
  - Finite tail outside [0, 1] -> clipped tail-wise to [0, 1], then sum capped to 1.
"""
import functools
import math
import numpy as np
from scipy.special import ndtr
from scipy.stats import norm, t, nct, beta as beta_dist

CANDIDATE_NAMES = ('i', 'ii', 'iii')


@functools.lru_cache(maxsize=8)
def _leggauss(n):
    return np.polynomial.legendre.leggauss(n)


def _nct_tails(core, crit, df, nc):
    """Evaluate upper and lower tails of nct(df, nc) via frozen rate.py."""
    rate = core._rate
    before = len(rate.PATHS)
    _ = rate.two_sided_rate(float(crit), float(df), float(nc))
    rec = rate.PATHS[-1]
    assert len(rate.PATHS) == before + 1
    u = float(rec['upper']['value'])
    l = float(rec['lower']['value'])
    return u, l, rec


def std_cumulants_group(core, lam, tau, theta, alpha, var_total):
    """Exact standardized 3rd and 4th cumulants (g1, g2) via 1D GH doubling.

    Standardizing each item by sqrt(var_total) avoids float64 roundoff failure
    when raw k4 ~ 1e5, while checking absolute doubling error <= 1e-10 on
    [mean_residual/sd, var/V, g1, g2].
    """
    if var_total <= 0.0:
        return dict(g1=0.0, g2=0.0, k3=0.0, k4=0.0, mean_residual=0.0,
                    variance_ratio=0.0, nodes=0, error=0.0, history=[])
    sd = math.sqrt(var_total)
    center = ndtr((lam[:, None] * alpha - tau)
                  / np.sqrt(lam * lam + theta)[:, None]).sum(axis=1)
    categories = np.arange(tau.shape[1] + 1)
    scaled_cats = [(categories - center[j]) / sd for j in range(len(lam))]
    previous = None
    history = []
    for nodes in [32, 64, 128, 256, 512, 1024, 2048, 4096]:
        x, w = core.quadrature(nodes)
        above = ndtr(((x + alpha)[:, None, None] * lam[None, :, None] - tau[None, :, :])
                     / np.sqrt(theta)[None, :, None])
        probs = np.diff(np.concatenate([np.zeros((*above.shape[:2], 1)), 1.0 - above,
                                        np.ones((*above.shape[:2], 1))], axis=2), axis=2)
        moments = np.zeros((nodes, 5))
        moments[:, 0] = 1.0
        for j in range(len(lam)):
            sc = scaled_cats[j]
            item = np.column_stack([np.ones(nodes)] + [
                probs[:, j, :] @ (sc ** k) for k in range(1, 5)])
            moments = np.column_stack([
                sum(math.comb(k, l) * moments[:, l] * item[:, k - l] for l in range(k + 1))
                for k in range(5)])
        m = np.array([math.fsum(w * moments[:, k]) for k in range(5)])
        g1 = m[3] - 3.0 * m[2] * m[1] + 2.0 * m[1] ** 3
        g2 = (m[4] - 4.0 * m[3] * m[1] - 3.0 * m[2] ** 2
              + 12.0 * m[2] * m[1] ** 2 - 6.0 * m[1] ** 4)
        current = np.array([m[1], m[2] - m[1] ** 2, g1, g2])
        error = None if previous is None else float(np.max(np.abs(current - previous)))
        history.append(dict(nodes=nodes, values=current.tolist(), doubling_error=error))
        if error is not None and error <= 1e-10:
            return dict(g1=float(g1), g2=float(g2),
                        k3=float(g1 * var_total ** 1.5),
                        k4=float(g2 * var_total ** 2),
                        mean_residual=float(current[0]),
                        variance_ratio=float(current[1]),
                        nodes=nodes, error=error, history=history)
        previous = current
    raise ArithmeticError('standardized cumulant doubling did not reach 1e-10: ' + repr(history))


def std_cumulants_condition(core, c, base=None):
    if base is None:
        base = core.analytic(c)
    lam, tau, tr, tf = core.arrays(c)
    return dict(
        r=std_cumulants_group(core, lam, tau, tr, 0.0, base['var_r']),
        f=std_cumulants_group(core, lam, tau, tf, c['alpha'], base['var_f']),
    )


def normal_satterthwaite(core, mr, vr, mf, vf, nr, nf):
    """Normal-theory pooled-t approximation with scale k and Satterthwaite df nu_star."""
    v = vr / nr + vf / nf
    nu = nr + nf - 2
    critical = float(t.ppf(0.975, nu))
    if v == 0.0:
        u0 = float(mf > mr)
        l0 = float(mf < mr)
        return dict(upper=u0, lower=l0, rate=float(mf != mr),
                    k=1.0, critical=critical, scaled_critical=critical,
                    delta=0.0, df=float(nu), df_eff=float(nu), v=0.0, vp=0.0)
    vp = ((nr - 1) * vr + (nf - 1) * vf) / nu
    v_p = vp * (1.0 / nr + 1.0 / nf)
    k = math.sqrt(v_p / v)
    delta = (mf - mr) / math.sqrt(v)
    denom_satt = (nr - 1) * vr * vr + (nf - 1) * vf * vf
    nu_star = ((nr - 1) * vr + (nf - 1) * vf) ** 2 / denom_satt
    scaled_c = k * critical
    u0, l0, path = _nct_tails(core, scaled_c, nu_star, delta)
    rate = min(1.0, max(0.0, u0) + max(0.0, l0)) if (math.isfinite(u0) and math.isfinite(l0)) else float('nan')
    return dict(upper=u0, lower=l0, rate=rate,
                k=k, critical=critical, scaled_critical=scaled_c,
                delta=delta, df=float(nu), df_eff=float(nu_star),
                v=v, vp=vp, path=path)


def normal_exact_beta(core, mr, vr, mf, vf, nr, nf):
    """Exact normal-theory pooled-t via 1D Beta-nct quadrature (node doubling tol 1e-12)."""
    v = vr / nr + vf / nf
    nu = nr + nf - 2
    critical = float(t.ppf(0.975, nu))
    if v == 0.0:
        u0 = float(mf > mr)
        l0 = float(mf < mr)
        return dict(upper=u0, lower=l0, rate=float(mf != mr),
                    k=1.0, critical=critical, scaled_critical=critical,
                    delta=0.0, df=float(nu), v=0.0, vp=0.0, nodes=0, quad_error=0.0)
    vp = ((nr - 1) * vr + (nf - 1) * vf) / nu
    v_p = vp * (1.0 / nr + 1.0 / nf)
    k = math.sqrt(v_p / v)
    delta = (mf - mr) / math.sqrt(v)
    scaled_c = k * critical
    if abs(vr - vf) <= 1e-15 * max(vr, vf, 1.0):
        u0, l0, _ = _nct_tails(core, scaled_c, nu, delta)
        rate = min(1.0, max(0.0, u0) + max(0.0, l0)) if (math.isfinite(u0) and math.isfinite(l0)) else float('nan')
        return dict(upper=u0, lower=l0, rate=rate,
                    k=k, critical=critical, scaled_critical=scaled_c,
                    delta=delta, df=float(nu), v=v, vp=vp, nodes=1, quad_error=0.0)
    a_b = (nr - 1) / 2.0
    b_b = (nf - 1) / 2.0
    lo = float(beta_dist.ppf(1e-15, a_b, b_b))
    hi = float(beta_dist.ppf(1.0 - 1e-15, a_b, b_b))
    fac = (1.0 / nr + 1.0 / nf) / v
    prev = None
    for nodes in [32, 64, 128, 256, 512]:
        xs, ws = _leggauss(nodes)
        bs = 0.5 * (hi - lo) * xs + 0.5 * (hi + lo)
        w = 0.5 * (hi - lo) * ws * beta_dist.pdf(bs, a_b, b_b)
        cs = critical * np.sqrt(fac * (vr * bs + vf * (1.0 - bs)))
        us = np.asarray(nct.sf(cs, nu, delta), dtype=float)
        ls = np.asarray(nct.sf(cs, nu, -delta), dtype=float)
        bad_u = (~np.isfinite(us)) | (us < 0.0) | (us > 1.0)
        bad_l = (~np.isfinite(ls)) | (ls < 0.0) | (ls > 1.0)
        if np.any(bad_u) or np.any(bad_l):
            for idx in np.where(bad_u | bad_l)[0]:
                ui, li, _ = _nct_tails(core, float(cs[idx]), nu, delta)
                us[idx] = ui
                ls[idx] = li
        u0 = float(np.dot(w, us))
        l0 = float(np.dot(w, ls))
        cur = (u0, l0)
        if prev is not None:
            err = max(abs(cur[0] - prev[0]), abs(cur[1] - prev[1]))
            if err <= 1e-12:
                rate = min(1.0, max(0.0, u0) + max(0.0, l0)) if (math.isfinite(u0) and math.isfinite(l0)) else float('nan')
                return dict(upper=u0, lower=l0, rate=rate,
                            k=k, critical=critical, scaled_critical=scaled_c,
                            delta=delta, df=float(nu), v=v, vp=vp, nodes=nodes, quad_error=err)
        prev = cur
    raise ArithmeticError('exact beta normal quadrature did not reach 1e-12')


def c1_cdf(y, delta, a, b):
    """First-order Edgeworth CDF correction C1(y; delta, a, b) for k*T_p <= y."""
    z = y - delta
    return float((a * (1.0 - z * z) + 3.0 * b * y * z) * norm.pdf(z) / 6.0)


def c2_cdf(y, delta, a, b, d4, e4, f4):
    """Second-order non-normal Edgeworth CDF correction C2(y; delta, ...).

    Vanishes identically when k3r=k3f=k4r=k4f=0 (a=b=d4=e4=f4=0).
    """
    z = y - delta
    k1_1 = -0.5 * b
    k2_1 = -delta * b
    k3_1 = a - 3.0 * b
    k1_2 = 0.375 * delta * f4
    k2_2 = -e4 + (1.0 + 0.25 * delta * delta) * f4 + 1.75 * b * b
    k3_2 = delta * (-1.5 * e4 + 1.5 * f4 + 3.75 * b * b)
    k4_2 = d4 - 6.0 * e4 + 3.0 * f4 - 6.0 * a * b + 18.0 * b * b
    c1 = k1_2
    c2 = 0.5 * k2_2 + 0.5 * k1_1 * k1_1
    c3 = k3_2 / 6.0 + 0.5 * k1_1 * k2_1
    c4 = k4_2 / 24.0 + (k1_1 * k3_1) / 6.0 + 0.125 * k2_1 * k2_1
    c5 = (k2_1 * k3_1) / 12.0
    c6 = (k3_1 * k3_1) / 72.0
    z2 = z * z
    H0 = 1.0
    H1 = z
    H2 = z2 - 1.0
    H3 = z * (z2 - 3.0)
    H4 = z2 * (z2 - 6.0) + 3.0
    H5 = z * (z2 * (z2 - 10.0) + 15.0)
    return float(-norm.pdf(z) * (c1 * H0 + c2 * H1 + c3 * H2 + c4 * H3 + c5 * H4 + c6 * H5))


def _apply_clip(raw_u, raw_l):
    """Invalid-value and tail-clipping rule."""
    if not (math.isfinite(raw_u) and math.isfinite(raw_l)):
        return float('nan'), float('nan'), float('nan'), False, False
    u = min(1.0, max(0.0, raw_u))
    l = min(1.0, max(0.0, raw_l))
    rate = min(1.0, u + l)
    clipped = bool(u != raw_u or l != raw_l or rate != u + l)
    return rate, u, l, clipped, True


def evaluate_from_cumulants(core, mr, vr, k3r, k4r, mf, vf, k3f, k4f, nr, nf, candidate='ii'):
    """Evaluate a pooled-t candidate ('i', 'ii', or 'iii') from population cumulants."""
    if candidate not in CANDIDATE_NAMES:
        raise ValueError('unknown candidate: ' + repr(candidate))
    base = core.rates_from_moments(mr, vr, mf, vf, nr, nf)
    orig_rate = float(base['rates']['pooled'])
    orig_path = core._rate.PATHS[-1]  # pooled follows Welch in frozen core.py
    orig_u = float(orig_path['upper']['value'])
    orig_l = float(orig_path['lower']['value'])
    v = vr / nr + vf / nf
    nu = nr + nf - 2
    if v == 0.0:
        u = float(mf > mr)
        l = float(mf < mr)
        r = float(mf != mr)
        return dict(candidate=candidate, rate=r, upper=u, lower=l,
                    normal_rate=r, normal_upper=u, normal_lower=l,
                    original_rate=orig_rate, original_upper=orig_u, original_lower=orig_l,
                    upper_correction=0.0, lower_correction=0.0,
                    a=0.0, b=0.0, d4=0.0, e4=0.0, f4=0.0,
                    k=1.0, delta=0.0, df=float(nu), df_eff=float(nu),
                    critical=float(t.ppf(0.975, nu)), clipped=False, finite=True)
    if candidate in ('i', 'ii'):
        norm_part = normal_satterthwaite(core, mr, vr, mf, vf, nr, nf)
    else:
        norm_part = normal_exact_beta(core, mr, vr, mf, vf, nr, nf)
    u0 = norm_part['upper']
    l0 = norm_part['lower']
    k = norm_part['k']
    delta = norm_part['delta']
    y = norm_part['scaled_critical']
    vp = norm_part['vp']
    wr = (nr - 1) / (nu * vp)
    wf = (nf - 1) / (nu * vp)
    a = (k3f / (nf * nf) - k3r / (nr * nr)) / (v ** 1.5)
    b = (wf * k3f / nf - wr * k3r / nr) / math.sqrt(v)
    du = -c1_cdf(y, delta, a, b)
    dl = c1_cdf(-y, delta, a, b)
    d4 = e4 = f4 = 0.0
    if candidate == 'ii':
        d4 = (k4f / (nf ** 3) + k4r / (nr ** 3)) / (v * v)
        e4 = (wf * k4f / (nf * nf) + wr * k4r / (nr * nr)) / v
        f4 = wf * wf * k4f / nf + wr * wr * k4r / nr
        du += -c2_cdf(y, delta, a, b, d4, e4, f4)
        dl += c2_cdf(-y, delta, a, b, d4, e4, f4)
    raw_u = u0 + du
    raw_l = l0 + dl
    rate, u, l, clipped, is_finite = _apply_clip(raw_u, raw_l)
    return dict(
        candidate=candidate,
        rate=rate, upper=u, lower=l,
        raw_upper=raw_u, raw_lower=raw_l,
        normal_rate=norm_part['rate'], normal_upper=u0, normal_lower=l0,
        original_rate=orig_rate, original_upper=orig_u, original_lower=orig_l,
        upper_correction=du, lower_correction=dl,
        a=a, b=b, d4=d4, e4=e4, f4=f4,
        k=k, delta=delta, df=float(nu),
        df_eff=norm_part.get('df_eff', float(nu)),
        critical=norm_part['critical'], scaled_critical=y,
        clipped=clipped, finite=is_finite,
    )


def evaluate_all_candidates(core, cumulants, c):
    """Evaluate original, normal parts, and all 3 candidates (i, ii, iii) on condition c."""
    base = core.analytic(c)
    nr = c['nr']
    nf = round(nr * c['ratio'])
    m3 = cumulants.condition(core, c, order=3)
    m4 = std_cumulants_condition(core, c, base=base)
    mr, vr = base['mean_r'], base['var_r']
    mf, vf = base['mean_f'], base['var_f']
    out = {}
    out['i'] = evaluate_from_cumulants(
        core, mr, vr, m3['r']['k3'], 0.0, mf, vf, m3['f']['k3'], 0.0, nr, nf, candidate='i')
    out['ii'] = evaluate_from_cumulants(
        core, mr, vr, m4['r']['k3'], m4['r']['k4'], mf, vf, m4['f']['k3'], m4['f']['k4'], nr, nf, candidate='ii')
    out['iii'] = evaluate_from_cumulants(
        core, mr, vr, m3['r']['k3'], 0.0, mf, vf, m3['f']['k3'], 0.0, nr, nf, candidate='iii')
    return dict(original=base, cumulants_k3=m3, cumulants_std=m4, candidates=out)


def compare_rate(core, approx_rate, k, R):
    """Wilson interval comparator: NaN/inf -> outside and |diff|=inf."""
    lo, hi = core.wilson(k, R)
    if not math.isfinite(approx_rate):
        return dict(interval=[lo, hi], inside=False, difference=float('inf'), invalid=True)
    return dict(interval=[lo, hi], inside=bool(lo <= approx_rate <= hi),
                difference=float(approx_rate - k / R), invalid=False)

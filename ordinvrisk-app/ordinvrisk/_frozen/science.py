"""Numerical routines for ordinal score moments and risk."""
import itertools
import numpy as np
from scipy.special import ndtr, ndtri
from scipy.optimize import minimize, minimize_scalar, brentq
from scipy.stats import rankdata, spearmanr, t, nct

from . import rate as _rate
two_sided_rate = _rate.two_sided_rate


def binary_closed(sr, sf):
    if sr == sf:
        return 0., 0.
    tau = sf * sr * np.sqrt(2 * np.log(sr / sf) / (sr*sr - sf*sf))
    return float(tau), float(abs(ndtr(tau / sf) - ndtr(tau / sr)))


def binary_optimum(sr, sf):
    tau, delta = binary_closed(sr, sf)
    grid = np.arange(200001, dtype=float) * 1e-4
    values = np.abs(ndtr(grid / sf) - ndtr(grid / sr))
    center = grid[int(np.argmax(values))]
    bounds = (max(0., center - 2e-4), min(20., center + 2e-4))
    opt = minimize_scalar(lambda x: -abs(ndtr(x / sf) - ndtr(x / sr)),
                          bounds=bounds, method='bounded',
                          options=dict(xatol=1e-12, maxiter=500))
    return dict(sr=float(sr), sf=float(sf), ratio=float(sr/sf),
                tau_closed=tau, delta_closed=delta, tau_numeric=float(opt.x),
                delta_numeric=float(-opt.fun), numeric_success=bool(opt.success),
                tau_difference=float(abs(tau-opt.x)),
                delta_difference=float(abs(delta+opt.fun)))


def multicategory(C, pi_min, ratio, starts=21, seed=20261120, tse=None):
    sr, sf = ratio, 1.
    rng = np.random.Generator(np.random.PCG64(seed))

    def probs(x):
        cdf = ndtr(x / sr)
        return np.diff(np.r_[0., cdf, 1.])

    def bias(x):
        return np.sum(ndtr(x / sf) - ndtr(x / sr))

    outcomes = []
    for i in range(starts):
        # Probabilities on the constrained simplex give feasible ordered starts.
        probabilities = pi_min + (1-C*pi_min) * rng.dirichlet(np.ones(C))
        initial = sr * ndtri(np.cumsum(probabilities)[:-1])
        opt = minimize(lambda x: -abs(bias(x)), initial, method='SLSQP',
                       constraints=[dict(type='ineq', fun=lambda x: probs(x)-pi_min)],
                       options=dict(maxiter=1000, ftol=1e-12))
        p = probs(opt.x)
        feasible = bool(np.all(np.diff(opt.x) >= 1e-9) and np.all(p >= pi_min-1e-10))
        outcomes.append(dict(start=i, initial=initial.tolist(),
            thresholds=opt.x.tolist(), probabilities=p.tolist(),
            value=float(abs(bias(opt.x))), feasible=feasible,
            success=bool(opt.success), message=str(opt.message), iterations=int(opt.nit)))
    accepted = [o for o in outcomes if o['feasible']]
    best = max(accepted, key=lambda x: x['value']) if accepted else None
    _, delta = binary_closed(sr, sf)
    # Unit-reference-SD convention (s0=1): supplied Tse vector is in reference SD units.
    tse_bias = None if tse is None else float(abs(bias(sr*np.asarray(tse))))
    return dict(C=C, pi_min=pi_min, ratio=ratio, sf=sf, starts=starts, seed=seed,
        outcomes=outcomes, accepted=len(accepted), rejected=starts-len(accepted),
        best_value=None if best is None else best['value'],
        best_thresholds=None if best is None else best['thresholds'],
        best_probabilities=None if best is None else best['probabilities'],
        attaining_count=0 if best is None else sum(abs(o['value']-best['value']) <= 1e-8 for o in accepted),
        itemwise_upper_bound=(C-1)*delta, tse_bias=tse_bias,
        interpretation='feasible lower bound from multistart search')


def rounded_ranks(values):
    return rankdata(np.round(np.asarray(values), 12), method='average')


def rho(x, y):
    return float(spearmanr(rounded_ranks(x), rounded_ranks(y)).statistic)


def dmacs(core, c):
    a = core.analytic(c)
    lam, tau, tr, tf = core.arrays(c)
    sd = np.sqrt((a['var_r'] + a['var_f'])/2)
    previous = None
    for nodes in [32, 64, 128, 256, 512, 1024, 2048, 4096]:
        x, w = core.quadrature(nodes)
        diff = (core.conditional(lam, tau, tf, x)
                - core.conditional(lam, tau, tr, x)).sum(axis=1)
        current = np.array([w @ diff, w @ (diff*diff)])
        if previous is not None:
            error = float(np.max(np.abs(current-previous)))
            # Check integrals and final standardized quantities at doubled nodes.
            standardized = np.array([current[0]/sd, np.sqrt(max(0., current[1]))/sd])
            old_standardized = np.array([previous[0]/sd, np.sqrt(max(0., previous[1]))/sd])
            error = max(error, float(np.max(np.abs(standardized-old_standardized))))
            if error <= 1e-10:
                signed = a['delta']/sd
                identity_errors = []
                for n in [100, 300, 1000]:
                    r = core.rates_from_moments(a['mean_r'], a['var_r'], a['mean_f'], a['var_f'], n, n)
                    identity_errors.append(abs(r['ncps']['Welch']-np.sqrt(n/2)*signed))
                return dict(unsigned=float(standardized[1]), signed=float(signed),
                    signed_integral=float(standardized[0]),
                    signed_integral_error=float(abs(current[0]-a['delta'])),
                    identity_max_error=float(max(identity_errors)),
                    quadrature_error=error, nodes=nodes, analytic=a)
        previous = current
    raise ArithmeticError('dMACS doubling failed absolute 1e-10')


def worst_case_grid():
    return [dict(C=C, shift=shift, p=p, d=d, theta=theta, J=10,
                 mode='constant', alpha=0., nr=300, ratio=1.)
            for C, shift, p, d, theta in itertools.product(
                [2,3,5,7], [0.,.5,1.,-1.], [1,3,5],
                [.25,.5,1.5625,2.25,4.], [.64,1.])]


def worst_case_condition(core, c):
    metrics = dmacs(core,c)
    a = metrics['analytic']
    ns = np.rint(np.geomspace(30.,3000.,25)).astype(int)
    def rate(n):
        return core.rates_from_moments(a['mean_r'],a['var_r'],a['mean_f'],a['var_f'],n,n)['rates']['Welch']
    curve = [dict(n=float(n),rate=rate(n)) for n in ns]
    crossings = [r['n'] for r in curve if r['rate'] > .1]
    return dict(condition=c, metrics=metrics,
                rates={str(n):rate(n) for n in [100,300,1000]}, curve=curve,
                first_over_10_percent=crossings[0] if crossings else '> 3000',
                n_grid_note='25 log-spaced n rounded to nearest integer, ties to even')


def worst_case_summary(rows):
    asym = [r for r in rows if r['condition']['shift'] != 0.]
    no_mirror = [r for r in asym if r['condition']['shift'] != -1.]
    correlations = []
    for n in [100,300,1000]:
        entry = dict(n=n)
        for name, subset in [('asymmetric',asym),('all',rows),('without_left',no_mirror)]:
            entry[name] = dict(count=len(subset),
                unsigned=rho([r['metrics']['unsigned'] for r in subset], [r['rates'][str(n)] for r in subset]),
                abs_signed=rho([abs(r['metrics']['signed']) for r in subset], [r['rates'][str(n)] for r in subset]))
        correlations.append(entry)
    du = np.array([r['metrics']['unsigned'] for r in asym])
    errors = np.array([r['rates']['300'] for r in asym])
    rank_du, rank_error = rounded_ranks(du), rounded_ranks(errors)
    worst = sorted(range(len(asym)),key=lambda k:(-abs(rank_du[k]-rank_error[k]),k))[:3]
    anomalies = [dict(row=asym[k], unsigned_rank=float(rank_du[k]),
                      rate_rank=float(rank_error[k]), gap=float(abs(rank_du[k]-rank_error[k]))) for k in worst]
    pairs = [(abs(errors[i]-errors[j]),i,j) for i in range(len(asym))
             for j in range(i+1,len(asym)) if abs(rank_du[i]-rank_du[j]) <= 5]
    pairs.sort(key=lambda p:(-p[0],p[1],p[2]))
    paired = [dict(first=asym[i],second=asym[j],rate_gap=float(gap),
                   unsigned_rank_gap=float(abs(rank_du[i]-rank_du[j]))) for gap,i,j in pairs[:3]]
    ties = {}
    for name, subset in [('all',rows),('asymmetric',asym),('without_left',no_mirror)]:
        values,counts = np.unique(np.round([r['rates']['1000'] for r in subset],12),return_counts=True)
        ties[name] = dict(tied_groups=int(sum(counts>1)),
            observations_in_ties=int(counts[counts>1].sum()),
            duplicate_excess=int(np.sum(counts-1)),
            rounded_exact_one=int(sum(counts[values==1.])),
            near_one_within_1e_8=int(sum(r['rates']['1000'] >= 1-1e-8 for r in subset)))
    return dict(correlations=correlations, anomalies=anomalies, pairs=paired,
                ties_at_1000=ties, complete=len(rows)==480,
                raw_rule_pass=(len(asym)==360 and all(r['asymmetric']['unsigned'] < .5 for r in correlations)),
                maximum_identity_error=max((r['metrics']['identity_max_error'] for r in rows),default=None),
                maximum_signed_integral_error=max((r['metrics']['signed_integral_error'] for r in rows),default=None))


def exchangeable_moments(core, c, ds):
    """Vectorized exact pair counting, same GH doubling; constant lambda, alpha=0.

    Used to make the prescribed fine boundary scans practical. At most 256 d
    values per call keeps even 4096-node arrays within a few hundred MiB.
    """
    assert c['mode'] == 'constant' and c['alpha'] == 0.
    ds = np.atleast_1d(ds).astype(float)
    lam, tau, tr, _ = core.arrays(c)
    mr, vr, er, kr = core.group_moments(lam, tau, tr, 0.)
    thresholds = tau[0]
    p, q = c['p'], c['J']-c['p']
    theta = c['theta']
    above = ndtr(-thresholds[None,:] / np.sqrt(.36+theta*ds[:,None]))
    mu = above.sum(axis=1)
    var = above @ (2*np.arange(1,c['C'])-1) - mu*mu
    base_above = ndtr(-thresholds / np.sqrt(.36+theta))
    base_mu = base_above.sum()
    base_var = base_above @ (2*np.arange(1,c['C'])-1) - base_mu*base_mu
    previous = None
    for nodes in [32,64,128,256,512,1024,2048,4096]:
        x, w = core.quadrature(nodes)
        conditional = ndtr((.6*x[None,:,None]-thresholds[None,None,:])
                           / np.sqrt(theta*ds[:,None,None])).sum(axis=2)
        base = ndtr((.6*x[:,None]-thresholds[None,:])/np.sqrt(theta)).sum(axis=1)
        aa = (conditional*conditional) @ w
        ab = conditional @ (w*base)
        bb = w @ (base*base)
        vf = (p*var + q*base_var + p*(p-1)*(aa-mu*mu)
              + q*(q-1)*(bb-base_mu*base_mu) + 2*p*q*(ab-mu*base_mu))
        values = np.column_stack([aa, ab, np.full(len(ds),bb), vf])
        if previous is not None:
            error = float(np.max(np.abs(values-previous)))
            if error <= 1e-10:
                return dict(mean_r=mr, var_r=vr, mean_f=p*mu+q*base_mu,
                            var_f=vf, quadrature_error=max(error,er), nodes=max(nodes,kr))
        previous = values
    raise ArithmeticError('boundary moments doubling failed absolute 1e-10')


def vector_welch(m, n):
    se2 = (m['var_r']+m['var_f'])/n
    df = se2**2 / ((m['var_r']/n)**2/(n-1) + (m['var_f']/n)**2/(n-1))
    nc = (m['mean_f']-m['mean_r'])/np.sqrt(se2)
    crit = t.ppf(.975,df)
    return two_sided_rate(crit,df,nc)


def boundary_segment(core, c, side, start, stop, heartbeat=None):
    """Scan index interval inclusive. Adjacent packages share an endpoint only."""
    offset = 1. if side == 'above' else .01
    ds = offset + np.arange(start,stop+1)*.001
    values = [[] for _ in range(3)]
    for k in range(0,len(ds),256):
        m = exchangeable_moments(core,c,ds[k:k+256])
        for col,n in enumerate([100,300,1000]):
            values[col].extend(vector_welch(m,n).tolist())
        if heartbeat:
            heartbeat(min(k+256,len(ds)),len(ds),'boundary d scan')
    rows = []
    for n, v in zip([100,300,1000],values):
        v = np.asarray(v)-.1
        roots = []
        for i in range(len(ds)-1):
            if v[i] == 0:
                roots.append(float(ds[i]))
            elif v[i]*v[i+1] < 0:
                def objective(d):
                    return float(vector_welch(exchangeable_moments(core,c,[d]),n)[0]-.1)
                roots.append(float(brentq(objective,ds[i],ds[i+1],xtol=1e-6)))
        if len(v) and v[-1] == 0:
            roots.append(float(ds[-1]))
        rows.append(dict(n=n, roots=roots))
    return dict(condition=c, side=side, scan_start=start, scan_stop=stop,
                rows=rows, method='1e-3 sign scan then brentq xtol=1e-6')

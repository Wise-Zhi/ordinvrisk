import itertools
import math

import numpy as np
from scipy.special import ndtr, ndtri
from scipy.stats import norm



def grid_larger():
    return list(itertools.product((3, 5, 10), (2, 4, 7), ("rare", "alternating", "symmetric"),
                                 ("all_2.25", "cancel", "one_item"), ((100, 10), (200, 40), (60, 30)),
                                 (.6, 1.5)))


def design(kind, index, factors, grid_id=None):
    j, c, profile, mode, (nr, nf), loading = factors
    q = np.arange(1, c) / c
    shifts = np.zeros(j)
    if kind == "small-support" and profile != "symmetric":
        high = .02 if profile == "rare" else .10
        q = (1 - high) * np.arange(1, c) / (c - 1)
    if kind == "larger-support" and profile == "rare":
        q = .98 * np.arange(1, c) / (c - 1)
    if profile == "alternating":
        shifts = (-1.) ** np.arange(j)
    theta = np.ones(j)
    if mode == "all_2.25":
        theta[:] = 2.25
    elif mode == "cancel":
        theta[:j // 2] = .25
        theta[j - j // 2:] = 4.
    elif mode == "one_item":
        theta[0] = 4.
    tau = np.sqrt(loading**2 + 1) * (ndtri(q)[None, :] + shifts[:, None])
    params = {"lambda": [loading] * j, "tau": tau.tolist(), "theta_r": [1.] * j,
              "theta_f": theta.tolist(), "alpha": 0.}
    return dict(section=kind, index=index, larger_grid_id=grid_id, J=j, C=c, profile=profile,
                ratio_pattern=mode, nr=nr, nf=nf, loading=loading, params=params)


def grid():
    factors = ((j, c, profile, mode, n, loading) for (j, c), loading, profile, mode, n in
               itertools.product(((1, 2), (1, 3), (2, 2)), (.6, 1.5),
                                 ("rare", "medium", "symmetric"), ("all_1", "all_2.25"),
                                 ((30, 15), (60, 60), (100, 20))))
    small = [design("small-support", i, f) for i, f in enumerate(factors)]
    all_larger = grid_larger()
    chosen = np.random.default_rng(20261128).choice(486, 120, replace=False)
    return small + [design("larger-support", i + 108, all_larger[k], int(k)) for i, k in enumerate(chosen)]


def wilson(k, n, confidence):
    z = norm.ppf((1 + confidence) / 2)
    p = k / n
    denominator = 1 + z*z/n
    center = (p + z*z/(2*n)) / denominator
    radius = z * np.sqrt(p*(1-p)/n + z*z/(4*n*n)) / denominator
    return [float(center - radius), float(center + radius)]


def seeds(design, mode, reps, start=0):
    index = design["index"]
    if mode == "formal":
        parent = np.random.SeedSequence(20261128).spawn(228)[index]
    elif mode == "recheck":
        parent = np.random.SeedSequence(20261130).spawn(108)[index]
    else:
        parent = np.random.SeedSequence(99, spawn_key=(index,))
    if start:
        parent = np.random.SeedSequence(parent.entropy, spawn_key=parent.spawn_key, n_children_spawned=start)
    return parent.spawn(reps)


def mc(app, design, repeat_seeds):
    core = app.api.core
    draw = app.api.generator.draw
    nr, nf = design["nr"], design["nf"]
    params = design["params"]
    counts = dict(Welch=0, pooled=0, zero_equal=0, zero_unequal=0, R=len(repeat_seeds))
    for start in range(0, len(repeat_seeds), 50):
        block = repeat_seeds[start:start+50]
        r, f = np.empty((len(block), nr)), np.empty((len(block), nf))
        for i, seed in enumerate(block):
            rng = np.random.Generator(np.random.PCG64(seed))
            r[i] = draw(params, rng, nr, False).sum(axis=1)
            f[i] = draw(params, rng, nf, True).sum(axis=1)
        result = core.tests(r, f)
        for name in ("Welch", "pooled"):
            counts[name] += int(result[name].sum())
        for name in ("zero_equal", "zero_unequal"):
            counts[name] += result[name]
    return counts


def compare_count(actual, expected, name):
    if actual != expected:
        raise ValueError(f"{name} rejection count mismatch: actual={actual}, expected={expected}")


def verify(app, simcore, design, repeat_seeds, counts):
    nr, nf, params = design["nr"], design["nf"], design["params"]
    observed = app.mc_check(params, nr, nf, len(repeat_seeds), repeat_seeds)["rejected"]
    compare_count(observed, counts["Welch"], "Welch")
    result = dict(Welch=observed, pooled=None, pooled_note="condition cannot be represented by simulation core.arrays")
    tau, theta = np.array(params["tau"]), np.array(params["theta_f"])
    if design["loading"] == .6 and np.all(tau == tau[0]):
        for p in range(1, design["J"]+1):
            cond = dict(J=design["J"], C=design["C"], mode="constant", shift=0., theta=1.,
                        thresholds=tau[0].tolist(), p=p, d=float(theta[0]), nr=nr, ratio=nf/nr, alpha=0.)
            _, _, _, candidate = simcore.arrays(cond)
            if np.array_equal(theta, candidate):
                observed = simcore.mc(cond, repeat_seeds)["pooled"]
                compare_count(observed, counts["pooled"], "pooled")
                result.update(pooled=observed, pooled_note="exactly representable")
                break
    return result


def category_probs(lam, tau, theta, alpha=0.):
    cdf = ndtr((tau - lam[:, None]*alpha) / np.sqrt(lam*lam+theta)[:, None])
    return np.diff(np.column_stack((np.zeros(len(lam)), cdf, np.ones(len(lam)))), axis=1)


def diagnostics(app, design):
    params = design["params"]
    lam, tau, tr, tf = [np.asarray(params[k]) for k in ("lambda", "tau", "theta_r", "theta_f")]
    out = {}
    for group, theta in (("r", tr), ("f", tf)):
        p_min = category_probs(lam, tau, theta).min(axis=1)
        moment = app.total_score_moments(params, group)
        out.update({f"cat_prob_item_min_{group}": p_min.tolist(),
                    f"cat_prob_min_{group}": float(p_min.min()), f"variance_{group}": moment["variance"],
                    f"skew_{group}": moment["k3"] / moment["variance"] ** 1.5})
    return out


def approximations(app, design):
    params, nr, nf = design["params"], design["nr"], design["nf"]
    values = app.evaluate(params, nr, nf)
    result = {key: values[key] for key in ("D_s", "D_u", "original", "corrected")}
    risk = app.pooled_risk(params, nr, nf)
    result.update({f"pooled_{k}": risk[k] for k in ("original", "rescaled", "edgeworth")})
    core = app.api.core
    try:
        arrays = [np.asarray(params[k]) for k in ("lambda", "tau", "theta_r", "theta_f")]
        tails = app.api.risk.evaluate_arrays(*arrays, nr, nf, 0.)["correction"]
    finally:
        core._rate.PATHS.clear()
    result.update({k: tails[k] for k in ("clipped", "upper", "lower", "original_upper", "original_lower",
                                         "upper_correction", "lower_correction")})
    result["corrected_sumclip"] = min(1., max(0., tails["original_upper"] + tails["upper_correction"]
                                            + tails["original_lower"] + tails["lower_correction"]))
    if not all(math.isfinite(value) for value in result.values()):
        raise ArithmeticError(f"nonfinite approximation: {result!r}")
    return result

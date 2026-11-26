"""Plug-in risk interval estimators (delta interval A and mean-shift interval B) and MC helper."""
import numpy as np
from scipy.special import ndtr

from . import core, estimation_bfi as fit, generator, numerical_bfi as delta_mod, risk


def probability(x):
    return np.isfinite(x) and 0 <= x <= 1


def interval_valid(bounds):
    return all(probability(x) for x in bounds) and bounds[0] <= bounds[1]


def raw_risk(p, nr, nf):
    return risk.evaluate_arrays(p["lambda"], p["tau"], np.ones(5), p["theta_f"], nr, nf, 0.0)


def difference(x):
    p = fit.unpack(x, "M1")
    common = np.square(p["lambda"])
    ref = ndtr(-p["tau"] / np.sqrt(common + 1)[:, None]).sum(axis=1).sum()
    focal = ndtr(-p["tau"] / np.sqrt(common + p["theta_f"])[:, None]).sum(axis=1).sum()
    return float(focal - ref)


def interval_b(x, covariance, raw, nr, nf, *, reverse=False):
    base = raw["quadrature"]["analytic"]
    mr, mf = base["mean_r"], base["mean_f"]
    center = mf - mr
    h = 1e-5
    g = np.array([(difference(x + e) - difference(x - e)) / (2 * h)
                  for e in np.eye(len(x))[:35] * h])
    variance = float(g @ covariance @ g)
    if not np.isfinite(variance) or variance < 0:
        raise ArithmeticError("invalid delta variance for total-score difference")
    se = np.sqrt(variance)
    bounds = center + np.array([-1.0, 1.0]) * 1.959963985 * se
    grid = np.linspace(*bounds, 201)
    grid[100] = center
    if bounds[0] <= 0 <= bounds[1]:
        grid = np.append(grid, 0.0)
    signed_grid = -grid if reverse else grid
    rates = [risk.corrected.tails(
        core, mr, base["var_r"], raw["r"]["k3"],
        mr + d, base["var_f"], raw["f"]["k3"], nr, nf)["rate"] for d in signed_grid]
    if not all(probability(r) for r in rates):
        raise ArithmeticError("invalid probability on interval b grid")
    low, high = min(rates), max(rates)
    point = raw["corrected"]
    error = abs(rates[100] - point)
    return dict(interval=[low, high], delta_hat=center, delta_se=float(se),
                delta_interval=bounds.tolist(), gradient=g.tolist(), grid_size=len(grid),
                mapped_center=rates[100], center_absolute_error=error,
                center_agrees=error <= 1e-12, contains_point=low <= point <= high,
                available=error <= 1e-12 and low <= point <= high)


def estimate(diagnosis, nr, nf, *, reverse=False):
    result = dict(point=None, a=None, b=None, interval_a_available=False,
                  interval_b_available=False, b_check_failed=False, numerical_failures=[])
    try:
        p = diagnosis["parameters"]
        if not all(np.all(np.isfinite(p[key])) for key in ("lambda", "tau", "theta_f")):
            raise ArithmeticError("nonfinite risk parameters")
        raw = raw_risk(p, nr, nf)
        if not all(probability(raw[k]) for k in ("corrected", "original", "K")):
            raise ArithmeticError("invalid probability from risk adapter")
        result["point"] = raw["corrected"]
    except (ArithmeticError, ValueError, np.linalg.LinAlgError) as error:
        result["numerical_failures"].append(str(error))
        return result
    if diagnosis["near_singular"]:
        result["a_reason"] = "observed information near singular"
        result["b_reason"] = result["a_reason"]
        return result
    covariance = None
    try:
        a = delta_mod.delta(diagnosis, nr, nf)
        if "outputs" in a:
            covariance = np.asarray(a["covariance"])
            result["a"] = a["outputs"]["corrected"]
            result["interval_a_available"] = interval_valid(result["a"]["interval"])
            if not result["interval_a_available"]:
                result["numerical_failures"].append("invalid interval a probability")
        else:
            result["a_reason"] = a["reason"]
            result["numerical_failures"].append(a["reason"])
    except (ArithmeticError, ValueError, np.linalg.LinAlgError) as error:
        result["numerical_failures"].append(str(error))
    try:
        if covariance is None:
            full = np.linalg.inv(np.asarray(diagnosis["information"]))
            if not np.all(np.isfinite(full)) or np.linalg.eigvalsh(full)[0] <= 0:
                raise ArithmeticError("non-positive-definite inverse observed information")
            covariance = full[:35, :35]
        result["b"] = interval_b(np.asarray(diagnosis["best"]["x"]),
                                 covariance, raw, nr, nf, reverse=reverse)
        result["interval_b_available"] = result["b"]["available"]
        result["b_check_failed"] = not result["b"]["available"]
    except (ArithmeticError, ValueError, np.linalg.LinAlgError) as error:
        result["numerical_failures"].append(str(error))
    return result


def draw_dataset(p, nr, nf, root, group, index):
    seed = np.random.SeedSequence(root, spawn_key=(group, index))
    rng = np.random.Generator(np.random.PCG64(seed))
    return [generator.draw(p, rng, nr, False), generator.draw(p, rng, nf, True)]


def mc_block(p, nr, nf, root, group, index, block_size, batch_size):
    seed = np.random.SeedSequence(root, spawn_key=(group, index))
    rng = np.random.Generator(np.random.PCG64(seed))
    count = zero_equal = zero_unequal = 0
    for first in range(0, block_size, batch_size):
        n = min(batch_size, block_size - first)
        r = generator.draw(p, rng, n * nr, False).sum(axis=1).reshape(n, nr)
        f = generator.draw(p, rng, n * nf, True).sum(axis=1).reshape(n, nf)
        tests = core.tests(r, f)
        count += int(np.count_nonzero(tests["Welch"]))
        zero_equal += tests["zero_equal"]
        zero_unequal += tests["zero_unequal"]
    return dict(rejections=count, trials=block_size, zero_equal=zero_equal,
                zero_unequal=zero_unequal, root=root, spawn_key=list(seed.spawn_key))

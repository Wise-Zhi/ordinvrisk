"""Published generator/test calls and independent acceptance checks."""
from math import sqrt
from time import process_time

import numpy as np
from scipy.stats import norm


BLOCK = 50
COUNT_KEYS = ("Welch", "pooled", "zero_equal", "zero_unequal")
FORMAL_ENTROPY = 20261155


def group_inputs(row):
    p = row["parameters"]
    r = {key: np.asarray(p["r"][key]) for key in ("lambda", "tau")}
    f = {key: np.asarray(p["f"][key]) for key in ("lambda", "tau")}
    f.update(theta_f=np.asarray(p["f"]["theta"]), alpha=p["alpha"], psi=p["psi"])
    return r, f


def rng_for(seed):
    return np.random.Generator(np.random.PCG64(seed))


def simulation(api, row, seeds):
    started = process_time()
    nr, nf = row["nr"], row["nf"]
    r, f = group_inputs(row)
    counts = dict.fromkeys(COUNT_KEYS, 0)
    for start in range(0, len(seeds), BLOCK):
        block = seeds[start:start + BLOCK]
        reference = np.empty((len(block), nr))
        focal = np.empty((len(block), nf))
        for i, seed in enumerate(block):
            rng = rng_for(seed)
            reference[i] = api.generator.draw(r, rng, nr, False).sum(axis=1)
            focal[i] = api.generator.draw(f, rng, nf, True).sum(axis=1)
        tests = api.core.tests(reference, focal)
        for key in ("Welch", "pooled"):
            counts[key] += int(tests[key].sum())
        for key in ("zero_equal", "zero_unequal"):
            counts[key] += tests[key]
    return {"R": len(seeds), **counts, "cpu_seconds": process_time() - started}


def slice_seeds(entropy, position, start, stop):
    # Direct child keys reproduce the specified SeedSequence(entropy).spawn(516)[position].spawn(R).
    return [np.random.SeedSequence(entropy, spawn_key=(position, i)) for i in range(start, stop)]


def same_generator(api, row, public, position):
    seeds = np.random.SeedSequence(20261157).spawn(4)[position].spawn(2000)
    result = simulation(api, row, seeds)
    expected = api.mc_check(public, row["nr"], row["nf"], 2000, seeds)
    return {"id": row["id"], "parameter_sha": row["parameter_sha"], "seed_position": position,
            "ours": result, "public": expected, "pass": result["Welch"] == expected["rejected"]}


def different_generator(api, analytic, row, position):
    counts = np.zeros((2, row["J"], row["C"]), dtype=np.int64)
    total_counts = np.zeros((2, row["J"] * (row["C"] - 1) + 1), dtype=np.int64)
    r, f = group_inputs(row)
    for seed in np.random.SeedSequence(20261156).spawn(2)[position].spawn(1000):
        rng = rng_for(seed)
        for g, (params, n) in enumerate(((r, row["nr"]), (f, row["nf"]))):
            values = api.generator.draw(params, rng, n, bool(g)) - 1
            for j, column in enumerate(values.T):
                counts[g, j] += np.bincount(column, minlength=row["C"])
            total_counts[g] += np.bincount(values.sum(axis=1), minlength=total_counts.shape[1])
    details = []
    for g, group in enumerate(("r", "f")):
        model = row["parameters"][group]
        exact = analytic.moments(api, model)
        api.core._rate.PATHS.clear()
        probability = analytic.marginal_probs(model)
        n = 1000 * row["nr" if g == 0 else "nf"]
        hist = total_counts[g]
        assert hist.sum() == n and np.all(counts[g].sum(axis=1) == n)
        scores = np.arange(len(hist), dtype=float)
        assert scores @ hist == (counts[g] @ np.arange(row["C"])).sum()
        mean = float(scores @ hist / n)
        centered = scores - mean
        variance = float(centered**2 @ hist / (n - 1))
        fourth = float(centered**4 @ hist / n)
        variance_limit = 4 * sqrt((fourth - (n - 3)/(n - 1) * variance**2) / n)
        mean_limit = 4 * sqrt(exact["variance"] / n)
        rate = counts[g] / n
        z = norm.ppf(.99995)
        den = 1 + z*z/n
        center = (rate + z*z/(2*n)) / den
        radius = z * np.sqrt(rate*(1-rate)/n + z*z/(4*n*n)) / den
        lo, hi = np.maximum(0., center - radius), np.minimum(1., center + radius)
        inside = (lo <= probability) & (probability <= hi)
        mean_pass = abs(mean - exact["mean"]) <= mean_limit
        variance_pass = abs(variance - exact["variance"]) <= variance_limit
        details.append({"group": group, "N": n, "score_origin": 0, "total_histogram": hist.tolist(),
                        "counts": counts[g].tolist(), "proportion": rate.tolist(),
                        "probability": probability.tolist(), "lower": lo.tolist(), "upper": hi.tolist(),
                        "inside": inside.tolist(), "sample_mean": mean, "exact_mean": exact["mean"],
                        "mean_limit": mean_limit, "mean_pass": mean_pass, "sample_variance": variance,
                        "exact_variance": exact["variance"], "variance_limit": variance_limit,
                        "fourth_central_moment": fourth, "variance_pass": variance_pass,
                        "comparisons": inside.size + 2,
                        "pass": bool(inside.all() and mean_pass and variance_pass)})
    return {"id": row["id"], "parameter_sha": row["parameter_sha"], "seed_position": position,
            "groups": details, "comparisons": sum(g["comparisons"] for g in details),
            "pass": all(g["pass"] for g in details)}

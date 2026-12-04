"""Probit draws and Monte Carlo checks. Store counts and sufficient statistics."""
from math import sqrt
from time import process_time

import numpy as np
from scipy.stats import norm

SIZES = (896, 1813)
GROUPS = ("r", "f")
POSITIONS = {"Aw": 0, "BC": 1, "D": 2, "Bpsi": 3}
BLOCK = 50


def seed_parent(stage, kind):
    base = np.random.SeedSequence(99 if stage == "smoke" else 20261134)
    if kind == "published":
        return base.spawn(5)[4] if stage == "smoke" else np.random.SeedSequence(20261135)
    return base.spawn(4)[POSITIONS[kind]]


def repetitions(parent, start, stop):
    # Identical keys to parent.spawn(R)[start:stop], independent of file partitioning.
    return [np.random.SeedSequence(parent.entropy, spawn_key=(*parent.spawn_key, i))
            for i in range(start, stop)]


def inputs(rng, n):
    return rng.standard_normal((n, 1)), rng.standard_normal((n, 5))


def scores(group, draws):
    lam, tau, theta = group
    eta, error = draws
    y = eta * lam + error * theta
    categories = np.zeros(y.shape, dtype=np.uint8)
    for cutoff in tau.T:
        categories += y > cutoff
    return categories, categories.sum(axis=1, dtype=np.int64)


def control_stats():
    return {"n": 0, "sum": 0, "sum_sq": 0, "categories": np.zeros((5, 6), dtype=np.int64)}


def observe(summary, categories, totals):
    summary["n"] += len(totals)
    summary["sum"] += int(totals.sum())
    summary["sum_sq"] += int(totals @ totals)
    for j, column in enumerate(categories.T):
        summary["categories"][j] += np.bincount(column, minlength=6)


def simulation(package, risk, cases, request):
    started = process_time()
    kind = request["kind"]
    seeds = repetitions(seed_parent(request["phase"], kind), request["start"], request["stop"])
    core = package.api.core
    if kind == "published":
        aw = cases["Aw"]
        stats = package.mc_check(risk.common_params(aw["r"], aw["f"]), *SIZES, len(seeds), seeds)
        return {"R": len(seeds), "counts": {"published": stats["rejected"]},
                "cpu_seconds": process_time() - started}

    names = [key for key in ("B", "C") if key in cases] if kind == "BC" else [kind]
    prepared = {}
    for name in names:
        prepared[name] = []
        for g in GROUPS:
            lam, tau, theta = risk.arrays(cases[name][g])
            prepared[name].append((lam, tau, np.sqrt(theta)))

    diagnostics = {g: control_stats() for g in GROUPS} if kind == "BC" else {}
    counts = dict.fromkeys(names, 0)
    pair = {"B_only": 0, "C_only": 0, "both": 0, "neither": 0}
    for offset in range(0, len(seeds), BLOCK):
        block = seeds[offset:offset + BLOCK]
        totals = {name: [np.empty((len(block), n), dtype=np.int16) for n in SIZES] for name in names}
        for i, seed in enumerate(block):
            rng = np.random.default_rng(seed)
            for g, n in enumerate(SIZES):
                draws = inputs(rng, n)
                for name in names:
                    categories, values = scores(prepared[name][g], draws)
                    totals[name][g][i] = values
                    if name == "B" and request["start"] + offset + i < request["diagnostic_R"]:
                        observe(diagnostics[GROUPS[g]], categories, values)
        indicator = {name: core.tests(*totals[name])["Welch"] for name in names}
        for name in names:
            counts[name] += int(indicator[name].sum())
        if kind == "BC":
            b, c = indicator["B"], indicator["C"]
            pair["B_only"] += int((b & ~c).sum())
            pair["C_only"] += int((c & ~b).sum())
            pair["both"] += int((b & c).sum())
            pair["neither"] += int((~b & ~c).sum())

    for stats in diagnostics.values():
        stats["categories"] = stats["categories"].tolist()
    return {"R": len(seeds), "counts": counts, "pair": pair, "diagnostics": diagnostics,
            "cpu_seconds": process_time() - started}


def wilson(prob, n, confidence):
    z = norm.ppf((1 + confidence) / 2)
    denom = 1 + z*z/n
    center = (prob + z*z/(2*n)) / denom
    margin = z * np.sqrt(prob * (1 - prob) / n + z*z/(4*n*n)) / denom
    return center - margin, center + margin


def summarize(package, risk, cases, risks, requests, diagnostics_repeats, required_repeats):
    counts = {}
    diagnostics = {g: control_stats() for g in GROUPS}
    pair = dict.fromkeys(("B_only", "C_only", "both", "neither"), 0)
    for request, result in requests:
        assert result["R"] == request["stop"] - request["start"]
        for name, rejected in result["counts"].items():
            summary = counts.setdefault(name, {"R": 0, "rejected": 0})
            summary["R"] += result["R"]
            summary["rejected"] += rejected
        for key, value in result.get("pair", {}).items():
            pair[key] += value
        for g, stats in result.get("diagnostics", {}).items():
            for key, value in stats.items():
                diagnostics[g][key] += np.asarray(value) if key == "categories" else value
    expected = set(cases) | {"published"}
    complete = {key: counts.get(key, {}).get("R") == required_repeats for key in sorted(expected)}
    for name, row in counts.items():
        row["rate"] = row["rejected"] / row["R"]
        if complete[name]:
            row["interval"] = package.api.core.wilson(row["rejected"], row["R"])
            if name != "published":
                lo, hi = row["interval"]
                row["corrected_inside"] = lo <= risks[name]["corrected"] <= hi
    n = sum(pair.values())
    if n == required_repeats and n > 1:
        d = pair["B_only"] - pair["C_only"]
        ss = pair["B_only"] + pair["C_only"]
        pair.update(estimate=d/n, se=sqrt((ss - d*d/n) / ((n-1)*n)))

    symmetric = {"status": "missing"}
    if complete.get("Aw") and complete.get("published"):
        p, q = (counts[key]["rate"] for key in ("Aw", "published"))
        difference = abs(p - q)
        limit = 3.29 * sqrt((p * (1 - p) + q * (1 - q)) / required_repeats)
        symmetric = {"status": "pass" if difference <= limit else "fail",
                     "difference": difference, "limit": limit, "our_rate": p, "public_rate": q}
    asymmetric = {"status": "not applicable" if "B" not in cases else "missing"}
    if "B" in cases and all(diagnostics[g]["n"] == n_g * diagnostics_repeats
                            for g, n_g in zip(GROUPS, SIZES)):
        asymmetric = {}
        for g, n_g in zip(GROUPS, SIZES):
            observed = diagnostics[g]
            n = observed["n"]
            assert n == n_g * diagnostics_repeats
            assert np.all(observed["categories"].sum(axis=1) == n)
            assert (observed["categories"] @ np.arange(6)).sum() == observed["sum"]
            p = risk.marginal_probs(cases["B"][g])
            lo, hi = wilson(p, n, .9999)
            proportion = observed["categories"] / n
            acceptable = (lo <= proportion) & (proportion <= hi)
            m = observed["sum"] / n
            v = (observed["sum_sq"] - observed["sum"]**2 / n) / (n - 1)
            moment = risks["B"][g]
            m_z = abs(m - moment["mean"]) / sqrt(moment["variance"] / n)
            v_z = abs(v - moment["variance"]) / (moment["variance"] * sqrt(2 / (n - 1)))
            asymmetric[g] = {
                "N": n, "count": observed["categories"].tolist(), "sum": observed["sum"],
                "sum_sq": observed["sum_sq"], "probability": p.tolist(), "proportion": proportion.tolist(),
                "lower": lo.tolist(), "upper": hi.tolist(), "inside": acceptable.tolist(),
                "mean": m, "variance": v, "mean_abs_se": m_z, "variance_abs_se": v_z,
                "matches": bool(acceptable.all() and max(m_z, v_z) <= 4),
            }
        asymmetric["status"] = "pass" if all(asymmetric[g]["matches"] for g in GROUPS) else "fail"
    return {"counts": counts, "paired": pair, "complete": complete, "section_4_2": {
        "symmetric": symmetric, "asymmetric": asymmetric,
        "eligible": symmetric["status"] == "pass" and asymmetric["status"] in ("pass", "not applicable"),
    }}

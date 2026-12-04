"""Assemble risks with a separate ordinal measurement model for each group."""
import csv
from copy import deepcopy
from math import sqrt

import numpy as np
from scipy.special import ndtr

NR, NF = 896, 1813
MOMENT_KEYS = ("mean", "variance", "k3")


def rows(path):
    with path.open(encoding="utf-8", newline="") as stream:
        return list(csv.DictReader(stream))


def read_group(path):
    data = rows(path)
    assert [r["item"] for r in data] == [f"A{i}" for i in range(1, 6)]
    assert all(float(r["intercept"]) == 0 for r in data)
    assert all(r["psi"] == data[0]["psi"] and r["alpha"] == data[0]["alpha"] for r in data)
    return {
        "lambda": [float(row["lambda"]) for row in data],
        "tau": [[float(row[f"tau{j}"]) for j in range(1, 6)] for row in data],
        "theta": [float(row["theta"]) for row in data],
        "psi": float(data[0]["psi"]),
        "alpha": 0.0,
        "fitted_alpha": float(data[0]["alpha"]),
    }


def scenarios(out):
    cases = {}
    for name in ("Aw", "B", "Bpsi"):
        if (out / f"{name}_1_parameters.csv").exists():
            cases[name] = {key: read_group(out / f"{name}_{g}_parameters.csv")
                           for g, key in enumerate(("r", "f"), 1)}
    cases["D"] = deepcopy(cases["Aw"])
    cases["D"]["f"]["theta"] = [1.0] * 5
    if "B" in cases:
        cases["C"] = deepcopy(cases["B"])
        cases["C"]["f"]["theta"] = [1.0] * 5
    return cases


def arrays(group):
    lam = np.asarray(group["lambda"]) * sqrt(group["psi"])
    return lam, np.asarray(group["tau"]), np.asarray(group["theta"])


def common_params(reference, focal):
    return {
        "lambda": reference["lambda"], "tau": reference["tau"],
        "theta_r": reference["theta"], "theta_f": focal["theta"], "alpha": 0.0,
        "psi": focal["psi"], "C": 6,
    }


def moments(api, group):
    lam, tau, theta = arrays(group)
    m, v, _, _ = api.core.group_moments(lam, tau, theta, 0.)
    k = api.cumulants.group(api.core, lam, tau, theta, 0., order=3)["k3"]
    return dict(zip(MOMENT_KEYS, (float(m), float(v), float(k))))


def risk(package, scenario):
    api = package.api
    core = api.core
    try:
        r, f = (moments(api, scenario[g]) for g in ("r", "f"))
        mr, vr, kr = (r[key] for key in MOMENT_KEYS)
        mf, vf, kf = (f[key] for key in MOMENT_KEYS)
        original = core.rates_from_moments(mr, vr, mf, vf, NR, NF)["rates"]["Welch"]
        corrected = api.corrected.tails(core, mr, vr, kr, mf, vf, kf, NR, NF)
        return {
            "r": r, "f": f, "D_s": (mf - mr) / sqrt((vr + vf) / 2),
            "original": float(original), "corrected": float(corrected["rate"]),
            "clipped": corrected["clipped"],
        }
    finally:
        core._rate.PATHS.clear()


def check_paths(package, cases, risks):
    api = package.api
    aw = cases["Aw"]
    assert all(aw["r"][key] == aw["f"][key] for key in ("lambda", "tau"))
    try:
        public = package.evaluate(common_params(aw["r"], aw["f"]), NR, NF)
    finally:
        api.core._rate.PATHS.clear()
    aw_diff = {key: abs(risks["Aw"][key] - public[key]) for key in ("original", "corrected")}
    report = {"Aw_public": public, "Aw_abs_diff": aw_diff}
    good = max(aw_diff.values()) <= 1e-12
    if "B" not in cases:
        report["B"] = "unavailable under section 2"
        return good, report
    b = cases["B"]
    swapped = deepcopy(b)
    swapped["r"]["lambda"], swapped["f"]["lambda"] = b["f"]["lambda"], b["r"]["lambda"]
    report["B"] = {}
    for g in ("r", "f"):
        group = b[g]
        expected = package.total_score_moments(common_params(group, group), "r")
        expected["mean"] -= len(group["lambda"])
        try:
            negative = moments(api, swapped[g])
        finally:
            api.core._rate.PATHS.clear()
        report["B"][g] = {
            "public_zero_based": expected, "per_group": risks["B"][g], "swapped": negative,
            "abs_diff": {k: abs(risks["B"][g][k] - expected[k]) for k in MOMENT_KEYS},
            "swapped_abs_diff": {k: abs(negative[k] - expected[k]) for k in MOMENT_KEYS},
        }
    positive = all(max(g["abs_diff"].values()) <= 1e-12 for g in report["B"].values())
    negative = any(max(g["swapped_abs_diff"].values()) > 1e-12 for g in report["B"].values())
    report.update(B_matches=positive, swapped_detected=negative)
    return good and positive and negative, report


def marginal_probs(group):
    lam, tau, theta = arrays(group)
    cdf = ndtr(tau / np.sqrt(lam * lam + theta)[:, None])
    return np.diff(cdf, axis=1, prepend=0.0, append=1.0)

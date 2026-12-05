"""Group-specific score moments, risk approximations, and acceptance checks."""
from copy import deepcopy
from math import isfinite, sqrt

import numpy as np
from scipy.special import ndtr


METHODS = {"corrected": "Welch", "original": "Welch", "K": "Welch",
           "rescaled": "pooled", "pooled_original": "pooled"}


def arrays(group):
    return tuple(np.asarray(group[key]) for key in ("lambda", "tau", "theta"))


def marginal_probs(group):
    lam, tau, theta = arrays(group)
    cdf = ndtr(tau / np.sqrt(lam * lam + theta)[:, None])
    return np.diff(cdf, axis=1, prepend=0., append=1.)


def moments(api, group):
    lam, tau, theta = arrays(group)
    m, v, _, _ = api.core.group_moments(lam, tau, theta, 0.)
    k = api.cumulants.group(api.core, lam, tau, theta, 0., order=3)["k3"]
    return {"mean": float(m), "variance": float(v), "k3": float(k)}


def compute(api, row, rule):
    p, nr, nf = (row[key] for key in ("parameters", "nr", "nf"))
    core = api.core
    out = {"numerical_failures": []}
    try:
        r, f = (moments(api, p[g]) for g in ("r", "f"))
        mr, vr, kr = r.values()
        mf, vf, kf = f.values()
        assert all(isfinite(x) for x in (*r.values(), *f.values())) and vr > 0 and vf > 0
        out.update(r=r, f=f, D_s=(mf - mr) / sqrt((vr + vf) / 2))
        pr, pf = (marginal_probs(p[g]) for g in ("r", "f"))
        assert all(np.isfinite(a).all() and ((0 <= a) & (a <= 1)).all() for a in (pr, pf))
        out["E_min"] = float(min(nr * pr.min(), nf * pf.min()))
        try:
            rates = core.rates_from_moments(mr, vr, mf, vf, nr, nf)["rates"]
            out.update(original=rates["Welch"], pooled_original=rates["pooled"])
        except ArithmeticError as exc:
            for key in ("original", "pooled_original"):
                out[key] = None
                out["numerical_failures"].append({"method": key, "output": repr(exc)})
        out["clipped"] = None
        try:
            corr = api.corrected.tails(core, mr, vr, kr, mf, vf, kf, nr, nf)
            out.update(corrected=corr["rate"], clipped=bool(corr["clipped"]))
        except ArithmeticError as exc:
            out["corrected"] = None
            out["numerical_failures"].append({"method": "corrected", "output": repr(exc)})
        for key, call in (
            ("rescaled", lambda: api.pooled_mod.normal_satterthwaite(core, mr, vr, mf, vf, nr, nf)["rate"]),
            ("K", lambda: api.calibration.K(api.rate, out["D_s"], nr, nf)),
        ):
            try:
                out[key] = call()
            except ArithmeticError as exc:
                out[key] = None
                out["numerical_failures"].append({"method": key, "output": repr(exc)})
        # Apply the selected form 2 diagnostic.
        assert rule["form"] == 2 and rule["c"] == 2
        out["alarm"] = True if out["E_min"] < rule["c"] else out["clipped"]
    finally:
        core._rate.PATHS.clear()
    for name in METHODS:
        if out[name] is None:
            continue
        probability = float(out[name])
        if isfinite(probability) and 0 <= probability <= 1:
            out[name] = probability
        else:
            out[name] = None
            out["numerical_failures"].append({"method": name, "output": repr(probability)})
    return out


def p0_check(api, row, rule, public):
    actual = compute(api, row, rule)
    try:
        expected = api.evaluate(public, row["nr"], row["nf"])
    finally:
        api.core._rate.PATHS.clear()
    fields = ("original", "corrected", "D_s", "K")
    diffs = {k: abs(actual[k] - expected[k]) if actual[k] is not None else None for k in fields}
    return {"id": row["id"], "parameter_sha": row["parameter_sha"],
            "actual": {k: actual[k] for k in fields}, "public": {k: expected[k] for k in fields},
            "differences": diffs, "pass": all(x is not None and x <= 1e-12 for x in diffs.values())}


def negative_check(api, row, rule, key):
    altered = deepcopy(row)
    p = altered["parameters"]
    p["f"][key] = p["r"][key]
    actual, control = [compute(api, r, rule)["corrected"] for r in (row, altered)]
    difference = abs(actual - control) if actual is not None and control is not None else None
    return {"id": row["id"], "parameter_sha": row["parameter_sha"], "changed": key,
            "corrected": actual, "control": control, "difference": difference,
            "pass": difference is not None and difference > 1e-6}

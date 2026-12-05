"""Independent design, diagnostics, and descriptive analysis."""
from itertools import product
import math

import numpy as np
from scipy.special import ndtr, ndtri


PARAMS = ("lambda", "tau", "theta_r", "theta_f", "alpha")


def parameter_key(condition):
    params = condition["params"]
    return (
        condition["nr"], condition["nf"],
        *(tuple(map(tuple, params[k])) if k == "tau"
          else tuple(params[k]) if k != "alpha" else params[k] for k in PARAMS),
    )


def independent(history, rule_sha):
    if not rule_sha:
        raise ValueError("Independent sampling requires the diagnostic rule SHA-256")
    levels = (
        (3, 5, 10, 20), (2, 4, 7), ("rare", "alternating", "symmetric"),
        ("all_0.6", "all_1.5", "heterogeneous"),
        ("all_2.25", "cancel", "single", "random"),
        ((100, 10), (200, 40), (60, 30), (300, 300)),
    )
    universe = list(product(*levels))
    eligible = [(i, item) for i, item in enumerate(universe)
                if not (item[0] != 20 and item[3] != "heterogeneous"
                        and item[4] != "random" and item[5] != (300, 300))]
    if len(universe) != 1728 or len(eligible) != 1242:
        raise ValueError("Unexpected sampling frame size")
    selected = np.random.default_rng(20261136).choice(1242, 160, replace=False)
    random_seeds = np.random.SeedSequence(20261150).spawn(160)
    rows = []
    for i, position in enumerate(selected):
        original_id, (j, c, profile, loading, mode, (nr, nf)) = eligible[position]
        lam = {
            "all_0.6": np.full(j, .6), "all_1.5": np.full(j, 1.5),
            "heterogeneous": .4 + 1.2 * np.arange(j) / (j - 1),
        }[loading]
        k = np.arange(1, c)
        cuts = ndtri(.98 * k / (c - 1) if profile == "rare" else k / c)
        shifts = (-1.) ** np.arange(j) if profile == "alternating" else np.zeros(j)
        tau = np.sqrt(lam * lam + 1)[:, None] * (cuts[None, :] + shifts[:, None])
        if mode == "random":
            theta = np.exp(np.random.default_rng(random_seeds[i]).uniform(
                math.log(.25), math.log(4), j)).tolist()
        elif mode == "cancel":
            theta = [.25] * (j // 2) + [1.] * (j % 2) + [4.] * (j // 2)
        elif mode == "single":
            theta = [4.] + [1.] * (j - 1)
        else:
            theta = [2.25] * j
        params = dict(zip(PARAMS, (lam.tolist(), tau.tolist(), [1.] * j, theta, 0.)))
        rows.append(dict(index=i, original_id=original_id, frame_id=int(position),
                         J=j, C=c, profile=profile, loading=loading, ratio_pattern=mode,
                         nr=nr, nf=nf, params=params))
    keys = {parameter_key(row) for row in rows}
    overlap = len(keys & {parameter_key(row) for row in history})
    if len(keys) != 160 or overlap:
        raise ValueError(f"Independent parameter check failed: unique={len(keys)}, overlap={overlap}")
    return dict(universe=1728, excluded=486, eligible=1242, overlap=overlap,
                rule_sha=rule_sha, rows=rows)


def diagnostics(app, condition):
    params = dict(condition["params"], alpha=0.)
    nr, nf = condition["nr"], condition["nf"]
    lam, tau, tr, tf = (np.asarray(params[key]) for key in PARAMS[:-1])
    values = app.evaluate(params, nr, nf)
    try:
        tails = app.api.risk.evaluate_arrays(lam, tau, tr, tf, nr, nf, 0.)["correction"]
    finally:
        app.api.core._rate.PATHS.clear()
    minima = {}
    for group, theta in (("r", tr), ("f", tf)):
        cdf = ndtr(tau / np.sqrt(lam * lam + theta)[:, None])
        probabilities = np.diff(np.column_stack((np.zeros(len(lam)), cdf, np.ones(len(lam)))), axis=1)
        item_min = probabilities.min(axis=1)
        minima[f"cat_prob_item_min_{group}"] = item_min.tolist()
        minima[f"cat_prob_min_{group}"] = float(item_min.min())
    original, corrected = values["original"], values["corrected"]
    return dict(minima, original=original, corrected=corrected, clipped=bool(tails["clipped"]),
                E_min=min(nr * minima["cat_prob_min_r"], nf * minima["cat_prob_min_f"]),
                magnitude=magnitude(corrected, original))


def magnitude(corrected, original):
    return abs(corrected - original) / max(original, .01)


def expected_diagnostics(row):
    values = {k: row[k] for k in ("original", "corrected", "clipped", "cat_prob_min_r",
                                   "cat_prob_min_f", "cat_prob_item_min_r", "cat_prob_item_min_f")}
    original, corrected = values["original"], values["corrected"]
    return dict(values, E_min=min(row["nr"] * values["cat_prob_min_r"],
                                 row["nf"] * values["cat_prob_min_f"]),
                magnitude=magnitude(corrected, original))


def differences(actual, expected):
    result = {}
    for key, reference in expected.items():
        value = actual[key]
        difference = float(np.max(np.abs(np.asarray(value, float) - reference)))
        result[key] = difference if math.isfinite(difference) else math.inf
    return result


def mark(rule, values):
    return bool(values["E_min"] < rule["c"]
                or (rule["form"] >= 2 and values["clipped"])
                or (rule["form"] == 3 and values["magnitude"] > rule["r"]))


def select_rule(rows):
    failures = [abs(row["diagnostics"]["corrected"] - row["reference"]) > .02 for row in rows]
    n_fail = sum(failures)
    candidates = []
    for form, c in product((1, 2, 3), (1, 2, 5, 10, 20)):
        for r in (.10, .25, .50) if form == 3 else (None,):
            rule = dict(form=form, c=c, r=r)
            flagged = [mark(rule, row["diagnostics"]) for row in rows]
            tp = sum(failure and flag for failure, flag in zip(failures, flagged))
            marked = sum(flagged)
            candidates.append(dict(rule, flagged=marked, true_positive=tp,
                                   sensitivity=tp / n_fail, flag_rate=marked / len(rows)))

    def tie_key(rule):
        return rule["flagged"], rule["form"], rule["c"], -(rule["r"] or 0)

    qualifying = [rule for rule in candidates if 10 * rule["true_positive"] >= 9 * n_fail]
    chosen = (min(qualifying, key=tie_key) if qualifying else
              min(candidates, key=lambda rule: (-rule["true_positive"], *tie_key(rule))))
    return dict(n=len(rows), failures=n_fail, selected=chosen, candidates=candidates,
                eligible_at_90_percent=len(qualifying), excluded=228 - len(rows))


def worst(history):
    return sorted(history, key=lambda row: (
        -abs(row["corrected"] - row["Welch"] / row["R"]), row["index"]))[:20]


def consistency(reference_record, mc):
    p1, n1 = reference_record["Welch"] / reference_record["R"], reference_record["R"]
    p2, n2 = mc["rate"], mc["R"]
    difference = abs(p1 - p2)
    limit = 3.29 * math.sqrt(p1 * (1 - p1) / n1 + p2 * (1 - p2) / n2)
    return dict(index=reference_record["index"], p1=p1, n1=n1, p2=p2, n2=n2,
                difference=difference, limit=limit, passed=difference <= limit)


def wilson(k, n, confidence):
    if n == 0:
        return None
    z = ndtri((1 + confidence) / 2)
    p = k / n
    scale = 1 + z*z/n
    center = (p + z*z/(2*n)) / scale
    radius = z * math.sqrt(p*(1-p)/n + z*z/(4*n*n)) / scale
    return [max(0., center - radius), min(1., center + radius)]


def evaluate_independent(rows, rule):
    result = {}
    for row in rows:
        values = row["diagnostics"]
        p, n = row["mc"]["rate"], row["mc"]["R"]
        error = abs(values["corrected"] - p)
        row.update(error=error, near_boundary=abs(error - .02) <= 2 * math.sqrt(p * (1-p) / n),
                   marks=dict(rule=mark(rule, values), clipped=values["clipped"],
                              published=row["warning"] is not None))
    for bound in (.015, .02, .025):
        failures = [row for row in rows if row["error"] > bound]
        others = [row for row in rows if row["error"] <= bound]
        result[str(bound)] = {}
        for name in ("rule", "clipped", "published"):
            tp = sum(row["marks"][name] for row in failures)
            tn = sum(not row["marks"][name] for row in others)
            result[str(bound)][name] = dict(
                n=len(rows), flagged=tp + len(others) - tn, failures=len(failures),
                nonfailures=len(others), tp=tp, tn=tn,
                sensitivity=tp / len(failures) if len(failures) >= 10 else None,
                sensitivity_ci=wilson(tp, len(failures), .95) if len(failures) >= 10 else None,
                specificity=tn / len(others) if others else None,
                specificity_ci=wilson(tn, len(others), .95),
                misses=[row["design"]["index"] for row in failures if not row["marks"][name]])
    return dict(summary=result, near_boundary=sum(row["near_boundary"] for row in rows), rows=rows)


def published_condition(app, row):
    conversion = dict(J=int, C=int, p=int, d=float, theta=float, mode=str,
                      shift=float, nr=int, ratio=float, alpha=float)
    condition = {key: cast(row[key]) for key, cast in conversion.items()}
    arrays = app.api.core.arrays(condition)
    params = dict(zip(PARAMS, (*(array.tolist() for array in arrays), 0.)))
    return dict(nr=condition["nr"], nf=round(condition["nr"] * condition["ratio"]),
                params=params, ordinal=int(row["ordinal"]), published_alpha=condition["alpha"])


def classification(app, rows, exact=False):
    details = []
    for row in rows:
        corrected, count, reps = row["corrected"], row["Welch"], row["R"]
        comparison = app.api.calibration.compare(app.api.core, corrected, count, reps)
        reference = row["exact_Welch"] if exact else comparison["mc"]
        informative = comparison["informative"]
        category = None
        if informative and (corrected > .10) != (reference > .10):
            category = "approx_high" if corrected > .10 else "approx_low"
        details.append(dict(index=row["index"], corrected=corrected, reference=reference,
                            mc_count=count, mc_R=reps, mc_wilson99=comparison["interval"],
                            informative=informative, category=category, error=abs(corrected-reference)))
    n = sum(row["informative"] for row in details)
    summary = {}
    for name in ("approx_high", "approx_low"):
        errors = [row["error"] for row in details if row["category"] == name]
        summary[name] = dict(count=len(errors), fraction=len(errors)/n if n else None,
                             max_error=max(errors, default=None))
    return dict(total=len(details), denominator=n, errors=summary, rows=details)

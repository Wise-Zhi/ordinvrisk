"""Replay the published calibration grid and assemble the two decompositions."""

import csv
from decimal import Decimal
import math

import numpy as np
from scipy.stats import t


METHODS = ("K", "K_delta", "original", "corrected")
REPLAY = {"K": "K", "original": "original_welch", "corrected": "corrected_welch"}
STEPS = (
    ("K_delta", "K"),
    ("original", "K_delta"),
    ("corrected", "original"),
    ("K_Welch_df", "K"),
    ("original", "K_Welch_df"),
)
TOL = 1e-12


def rate_at(rate, df, nc):
    return float(rate.two_sided_rate(t.ppf(.975, df), df, nc))


def replay(study, grid, published):
    rows = []
    for entry, csv_row in zip(grid, published, strict=True):
        if any(entry[key] != int(csv_row[key]) for key in ("ordinal", "full_grid_id")):
            raise ValueError(f"Grid ID mismatch at ordinal {entry['ordinal']}")
        condition = entry["condition"]
        if any(type(value)(csv_row[key]) != value for key, value in condition.items()):
            raise ValueError(f"Grid parameter mismatch at ordinal {entry['ordinal']}")
        analytic = study.calibration.evaluate(
            study.core, study.science, study.rate, study.corrected, study.cumulants, condition
        )
        rows.append({
            "ordinal": entry["ordinal"], "full_grid_id": entry["full_grid_id"],
            "eligible": analytic["eligible"], "errors": str(analytic["errors"]),
            **{key: analytic[key] for key in REPLAY},
            **{f"published_{col}": float(csv_row[col]) for col in REPLAY.values()},
        })
        for rate_module in (study.core._rate, study.science._rate, study.rate):
            rate_module.PATHS.clear()
        for key, col in REPLAY.items():
            value = analytic[key]
            rows[-1][f"diff_{key}"] = None if value is None else abs(value - float(csv_row[col]))
    return rows


def assemble(study, grid, published, replayed):
    rows = []
    for entry, csv_row, previous in zip(grid, published, replayed, strict=True):
        cond = entry["condition"]
        nr, nf = cond["nr"], round(cond["nr"] * cond["ratio"])
        lam, tau, tr, tf = study.core.arrays(cond)
        mr, vr, _, _ = study.core.group_moments(lam, tau, tr, 0.)
        mf, vf, _, _ = study.core.group_moments(lam, tau, tf, cond["alpha"])
        delta = mf - mr
        ds = delta / math.sqrt((vr + vf) / 2)
        variance_ratio, q = vf / vr, nf / nr
        a, b = vr / nr, vf / nf
        df_k = nr + nf - 2
        df_w = (a + b)**2 / (a*a / (nr - 1) + b*b / (nf - 1))
        delta_k = ds * math.sqrt(nr * nf / (nr + nf))
        delta_w = delta / math.sqrt(a + b)
        k = rate_at(study.rate, df_k, delta_k)
        package_k = study.calibration.K(study.rate, ds, nr, nf)
        original = rate_at(study.rate, df_w, delta_w)
        ratio_formula = math.sqrt((1 + variance_ratio) * (1 + q) / (2 * (variance_ratio + q)))
        count, repetitions = int(csv_row["mc_welch_rejected"]), int(csv_row["mc_R"])
        mc = study.calibration.compare(study.core, k, count, repetitions)
        rows.append({
            "ordinal": entry["ordinal"], "full_grid_id": entry["full_grid_id"], **cond,
            "nf": nf, "v_r": vr, "v_f": vf, "delta": delta, "D_s": ds, "R_sigma": variance_ratio,
            "q": q, "delta_K": delta_k, "delta_W": delta_w, "df_K": df_k, "df_W": df_w,
            "K": k, "K_delta": rate_at(study.rate, df_k, delta_w), "original": original,
            "corrected": previous["corrected"], "K_Welch_df": rate_at(study.rate, df_w, delta_k),
            "package_K": package_k, "published_original": float(csv_row["original_welch"]),
            "diff_package_K": abs(k - package_k),
            "diff_replayed_K": abs(k - previous["K"]),
            "diff_published_original": abs(original - float(csv_row["original_welch"])),
            "ncp_ratio_relative_diff": abs(delta_w / delta_k / ratio_formula - 1) if delta else None,
            "mc_rejected": count, "mc_R": repetitions, "mc": mc["mc"],
            "mc_lo": mc["interval"][0], "mc_hi": mc["interval"][1],
            "informative": mc["informative"], "mc_se": math.sqrt(mc["mc"] * (1 - mc["mc"]) / repetitions),
        })
        study.rate.PATHS.clear()
    return rows


def failed(value):
    return value is None or not math.isfinite(value) or value > TOL


def statistics(rows):
    informative = [row for row in rows if row["informative"]]
    errors = {}
    for method in METHODS:
        diffs = np.array([row[method] - row["mc"] for row in rows])
        index = int(np.argmax(np.abs(diffs)))
        errors[method] = {
            "mean": float(diffs.mean()), "mae": float(np.abs(diffs).mean()),
            "rmse": float(np.sqrt(np.mean(diffs**2))), "max_abs": float(abs(diffs[index])),
            "max_ordinal": rows[index]["ordinal"], "max_full_grid_id": rows[index]["full_grid_id"],
            "covered": sum(row["mc_lo"] <= row[method] <= row["mc_hi"] for row in rows),
            "class_agrees": sum((row[method] > .10) == (row["mc"] > .10) for row in informative),
        }
    step_stats = []
    for after, before in STEPS:
        diffs = np.array([row[after] - row[before] for row in rows])
        step_stats.append({
            "before": before, "after": after, "mean": float(diffs.mean()),
            "mean_abs": float(np.abs(diffs).mean()),
            "quantiles": np.quantile(diffs, [0, .05, .25, .5, .75, .95, 1]).tolist(),
        })
    groups = []
    partitions = {
        "R_sigma": (("≤ .8", lambda x: x <= .8), ("(.8, 1.25]", lambda x: .8 < x <= 1.25),
                    ("> 1.25", lambda x: x > 1.25)),
        "q": (("< 1", lambda x: x < 1), ("= 1", lambda x: x == 1), ("> 1", lambda x: x > 1)),
    }
    for key, bins in partitions.items():
        for label, predicate in bins:
            selected = [row for row in rows if predicate(row[key])]
            groups.append({
                "variable": key, "bin": label, "count": len(selected),
                "mae": {method: float(np.mean([abs(row[method] - row["mc"]) for row in selected]))
                        if selected else None for method in METHODS},
            })
    return {
        "n": len(rows), "n_informative": len(informative), "errors": errors, "steps": step_stats,
        "groups": groups, "mc_se_median": float(np.median([row["mc_se"] for row in rows])),
    }


def run(study, grid, csv_path, limit, write_csv):
    with csv_path.open(encoding="utf-8", newline="") as stream:
        published = list(csv.DictReader(stream))
    if len(grid) != 200 or len(published) != 200:
        raise ValueError(f"Expected 200 rows in each input, got {len(grid)} and {len(published)}")
    # Audit precision over the entire source before comparing any values.
    precision = {}
    for col in REPLAY.values():
        decimals = [Decimal(row[col]) for row in published]
        precision[col] = {
            "minimum_significant_digits": min(len(num.as_tuple().digits) for num in decimals),
            "coarsest_decimal_place": max(num.as_tuple().exponent for num in decimals),
        }
        if precision[col]["coarsest_decimal_place"] > -12:
            raise ValueError(f"Unexpected source precision for {col}: {precision[col]}")
    grid, published = grid[:limit], published[:limit]
    replayed = replay(study, grid, published)
    write_csv("replay.csv", replayed)
    replay_keys = tuple(f"diff_{key}" for key in REPLAY)
    replay_failures = [row["ordinal"] for row in replayed
                       if any(failed(row[key]) for key in replay_keys)]
    result = {
        "precision": precision, "checked": len(replayed), "replay_failures": replay_failures,
        "replay_max": maxima(replayed, replay_keys),
    }
    if replay_failures:
        return {**result, "status": "replay failed"}
    rows = assemble(study, grid, published, replayed)
    write_csv("assembly.csv", rows)
    checks = ("diff_package_K", "diff_replayed_K", "diff_published_original", "ncp_ratio_relative_diff")
    failures = [row["ordinal"] for row in rows
                if any(failed(row[key]) for key in checks
                       if key != "ncp_ratio_relative_diff" or row["delta"] != 0)]
    result.update(assembly_failures=failures, assembly_max=maxima(rows, checks),
                  zero_delta=sum(row["delta"] == 0 for row in rows))
    if failures:
        return {**result, "status": "assembly failed"}
    write_csv("conditions.csv", rows)
    return {**result, "status": "complete", "statistics": statistics(rows)}


def maxima(rows, keys):
    return {key: max((row[key] for row in rows if row[key] is not None), default=None) for key in keys}

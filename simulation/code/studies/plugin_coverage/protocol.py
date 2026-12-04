"""Ordinal replication generation and interval-coverage statistics."""
from collections import Counter
import math
from typing import Any

import numpy as np
from scipy.stats import norm

ITEMS = ["A1", "A2", "A3", "A4", "A5"]


def draw_replication_data(api, condition: dict[str, Any], seed, truth_params: dict[str, Any],
                          n_r_override: int | None = None, n_f_override: int | None = None) -> tuple[np.ndarray, np.ndarray]:
    """Generate reference then focal group data using frozen generator.draw with one PCG64 stream."""
    cond = condition
    p = truth_params[cond["truth_name"]]
    nr = cond["n_r"] if n_r_override is None else n_r_override
    nf = cond["n_f"] if n_f_override is None else n_f_override
    r_params = {"lambda": np.asarray(p["r"]["lambda"]), "tau": np.asarray(p["r"]["tau"])}
    f_params = {
        "lambda": np.asarray(p["f"]["lambda"]),
        "tau": np.asarray(p["f"]["tau"]),
        "theta_f": np.asarray(p["f"]["theta"]),
        "alpha": p["alpha"],
        "psi": p["psi"],
    }
    rng = np.random.Generator(np.random.PCG64(seed))
    ref = api.generator.draw(r_params, rng, nr, False).astype(np.uint8)
    foc = api.generator.draw(f_params, rng, nf, True).astype(np.uint8)
    return ref, foc


def formal_data_seed(cond_id: int, rep_id: int, entropy: int) -> np.random.SeedSequence:
    return np.random.SeedSequence(entropy).spawn(8)[cond_id].spawn(500)[rep_id]


def truth_param_named_dict(condition: dict[str, Any], truth_params: dict[str, Any]) -> dict[str, float]:
    """Return {param_name: true_value} aligned with worker.R named parameter export."""
    cond = condition
    p = truth_params[cond["truth_name"]]
    out: dict[str, float] = {}
    for j, item in enumerate(ITEMS):
        out[f"lambda_{item}"] = float(p["r"]["lambda"][j])
    for j, item in enumerate(ITEMS):
        for k in range(5):
            out[f"tau_{item}_t{k+1}"] = float(p["r"]["tau"][j][k])
    for j, item in enumerate(ITEMS):
        out[f"theta_r_{item}"] = float(p["r"]["theta"][j])
    for j, item in enumerate(ITEMS):
        out[f"theta_f_{item}"] = float(p["f"]["theta"][j])
    out["psi"] = float(p["psi"])
    out["alpha"] = float(p["alpha"])
    if cond["model_type"] == "partial":
        for j, item in enumerate(ITEMS):
            out[f"lambda_f_{item}"] = float(p["f"]["lambda"][j])
        for j, item in enumerate(ITEMS):
            for k in range(5):
                out[f"tau_f_{item}_t{k+1}"] = float(p["f"]["tau"][j][k])
    return out


def param_type_of(name: str) -> str:
    if name.startswith("lambda_f_"):
        return "lambda_f"
    if name.startswith("lambda_"):
        return "lambda"
    if name.startswith("tau_f_"):
        return "tau_f"
    if name.startswith("tau_"):
        return "tau"
    if name.startswith("theta_f_"):
        return "theta_f"
    if name.startswith("theta_r_"):
        return "theta_r"
    if name == "alpha":
        return "alpha"
    if name == "psi":
        return "psi"
    raise ValueError(f"Unknown parameter name: {name}")


def wilson_interval(k: int, n: int, level: float = 0.95) -> tuple[float, float]:
    if n <= 0:
        return (float("nan"), float("nan"))
    z = float(norm.ppf(0.5 + 0.5 * level))
    p = k / n
    z2 = z * z
    denom = 1.0 + z2 / n
    center = (p + z2 / (2.0 * n)) / denom
    half = z * math.sqrt(p * (1.0 - p) / n + z2 / (4.0 * n * n)) / denom
    return (max(0.0, center - half), min(1.0, center + half))


CATEGORIES = (
    "fit_timeout",
    "fit_error",
    "nonconverged",
    "post_check_false",
    "extract_error",
    "risk_numeric_error",
    "usable",
)


def summarize_condition(
    condition: dict[str, Any],
    records: list[dict[str, Any]],
    truth_i: float,
    truth_ii: float,
    truth_ii_trials: int,
    truth_params_named: dict[str, float],
    planned_reps: int = 500,
    ml_reference: dict[str, Any] | None = None,
) -> dict[str, Any]:
    cond_id = condition["id"]
    n_run = len(records)
    not_run = max(0, planned_reps - n_run)

    cat_counts = {c: 0 for c in CATEGORIES}
    extract_err_reasons: Counter[str] = Counter()
    unavail_reasons: Counter[str] = Counter()
    converged_post_ok = 0
    extract_ok_count = 0

    usable_recs = []
    avail_recs = []

    for rec in records:
        cat = rec["category"]
        if cat not in cat_counts:
            raise ValueError(f"Unknown category: {cat}")
        cat_counts[cat] += 1
        if rec.get("converged") is True and rec.get("post_check") is True:
            converged_post_ok += 1
        if rec.get("extract_ok") is True:
            extract_ok_count += 1
        elif cat == "extract_error":
            extract_err_reasons[str(rec.get("extract_error_msg") or "unknown")] += 1
        if cat == "usable":
            usable_recs.append(rec)
            if rec.get("interval_status") == "Available":
                avail_recs.append(rec)
            else:
                unavail_reasons[str(rec.get("interval_reason") or "unknown")] += 1

    n_usable = len(usable_recs)
    n_avail = len(avail_recs)
    n_unavail = n_usable - n_avail

    # 1 & 2. Convergence and extraction rates (denominator: N_run)
    conv_rate = (converged_post_ok / n_run) if n_run > 0 else None
    extract_rate = (extract_ok_count / n_run) if n_run > 0 else None

    # 3. Parameter bias (aligned strictly by parameter name; denominator: n_usable)
    per_param: dict[str, Any] = {}
    by_type_diffs: dict[str, list[np.ndarray]] = {}
    if n_usable > 0:
        for pname, tval in truth_params_named.items():
            ests = []
            for rec in usable_recs:
                pdict = rec.get("params") or {}
                if pname not in pdict:
                    raise KeyError(f"Parameter {pname} missing in usable replication ({cond_id}, {rec.get('rep')})")
                ests.append(float(pdict[pname]))
            arr = np.asarray(ests, dtype=np.float64)
            diff = arr - float(tval)
            mean_bias = float(np.mean(diff))
            rmse = float(np.sqrt(np.mean(diff * diff)))
            max_abs = float(np.max(np.abs(diff)))
            ptype = param_type_of(pname)
            per_param[pname] = {
                "type": ptype,
                "truth": float(tval),
                "mean_est": float(np.mean(arr)),
                "mean_bias": mean_bias,
                "rmse": rmse,
                "max_abs_bias": max_abs,
                "n": n_usable,
            }
            by_type_diffs.setdefault(ptype, []).append(diff)

    by_type: dict[str, Any] = {}
    for ptype, diff_list in by_type_diffs.items():
        all_d = np.concatenate(diff_list)
        per_p_means = [float(np.mean(d)) for d in diff_list]
        by_type[ptype] = {
            "n_params": len(diff_list),
            "n_usable": n_usable,
            "mean_bias": float(np.mean(all_d)),
            "rmse": float(np.sqrt(np.mean(all_d * all_d))),
            "max_abs_bias": float(np.max(np.abs(all_d))),
            "max_abs_param_mean_bias": float(max(abs(m) for m in per_p_means)),
        }

    # 4. Risk bias (denominator: n_usable)
    if n_usable > 0:
        r_hats = np.asarray([float(rec["corrected"]) for rec in usable_recs], dtype=np.float64)
        ds_hats = np.asarray([float(rec["D_s"]) for rec in usable_recs], dtype=np.float64)
        di = r_hats - float(truth_i)
        dii = r_hats - float(truth_ii)
        gt_010 = int(np.sum(r_hats > 0.10))
        risk_stats = {
            "n_usable": n_usable,
            "mean_corrected": float(np.mean(r_hats)),
            "sd_corrected": float(np.std(r_hats, ddof=1)) if n_usable > 1 else None,
            "mean_D_s": float(np.mean(ds_hats)),
            "bias_i": float(np.mean(di)),
            "rmse_i": float(np.sqrt(np.mean(di * di))),
            "bias_ii": float(np.mean(dii)),
            "rmse_ii": float(np.sqrt(np.mean(dii * dii))),
            "gt_010_count": gt_010,
            "gt_010_prop": gt_010 / n_usable,
        }
    else:
        risk_stats = None

    # 5. Coverage (alpha: denom = n_avail; beta: denom = n_run)
    cov_i_count = 0
    cov_ii_count = 0
    widths = []
    lower_lt_005_count = 0
    for rec in avail_recs:
        lo = float(rec["interval_lower"])
        hi = float(rec["interval_upper"])
        if lo <= float(truth_i) <= hi:
            cov_i_count += 1
        if lo <= float(truth_ii) <= hi:
            cov_ii_count += 1
        widths.append(hi - lo)
        if lo < 0.05:
            lower_lt_005_count += 1

    def _cov_block(k: int, denom: int) -> dict[str, Any]:
        if denom <= 0:
            return {"covered": k, "denom": denom, "rate": None, "wilson_95": None}
        w_lo, w_hi = wilson_interval(k, denom, 0.95)
        return {"covered": k, "denom": denom, "rate": k / denom, "wilson_95": [w_lo, w_hi]}

    coverage = {
        "truth_i_alpha": _cov_block(cov_i_count, n_avail),
        "truth_i_beta": _cov_block(cov_i_count, n_run),
        "truth_ii_alpha": _cov_block(cov_ii_count, n_avail),
        "truth_ii_beta": _cov_block(cov_ii_count, n_run),
        "truncated": n_run < planned_reps,
    }

    # 6. Interval width & availability
    interval_stats = {
        "available": n_avail,
        "unavailable": n_unavail,
        "denom_usable": n_usable,
        "unavailable_reasons": dict(unavail_reasons),
        "mean_width": float(np.mean(widths)) if n_avail > 0 else None,
        "lower_lt_005_count": lower_lt_005_count if n_avail > 0 else None,
        "lower_lt_005_prop": (lower_lt_005_count / n_avail) if n_avail > 0 else None,
    }

    mc_se = (
        math.sqrt(truth_ii * (1.0 - truth_ii) / truth_ii_trials)
        if (truth_ii_trials > 0 and 0.0 <= truth_ii <= 1.0)
        else None
    )

    return {
        "condition": cond_id,
        "truth_name": condition["truth_name"],
        "n_r": condition["n_r"],
        "n_f": condition["n_f"],
        "model_type": condition["model_type"],
        "planned_reps": planned_reps,
        "N_run": n_run,
        "not_run": not_run,
        "categories": cat_counts,
        "converged_and_post_check": converged_post_ok,
        "convergence_rate": conv_rate,
        "extract_ok": extract_ok_count,
        "extract_rate": extract_rate,
        "extract_error_reasons": dict(extract_err_reasons),
        "truth_i": float(truth_i),
        "truth_ii": float(truth_ii),
        "truth_ii_trials": int(truth_ii_trials),
        "truth_ii_mc_se": mc_se,
        "truth_diff_i_minus_ii": float(truth_i) - float(truth_ii),
        "parameter_bias_by_type": by_type,
        "parameter_bias_per_param": per_param,
        "risk": risk_stats,
        "coverage": coverage,
        "interval": interval_stats,
        "ml_comparison": ml_reference,
    }

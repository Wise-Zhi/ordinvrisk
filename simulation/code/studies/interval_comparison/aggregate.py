"""Condition-level interval summaries."""

from collections import Counter
import math
import numpy as np
from scipy.stats import norm

WILSON_Z = float(norm.ppf(0.975))


def wilson_ci(k, n, z=WILSON_Z):
    if n <= 0:
        return [None, None]
    p = k / n
    z2 = z * z
    denom = 1.0 + z2 / n
    center = (p + z2 / (2.0 * n)) / denom
    half = (z * math.sqrt((p * (1.0 - p) + z2 / (4.0 * n)) / n)) / denom
    return [max(0.0, center - half), min(1.0, center + half)]


def coverage_tier(cov_alpha, n_avail, avail_rate):
    if n_avail == 0 or cov_alpha is None:
        return "no interval available"
    if cov_alpha >= 0.93:
        tier = "good"
    elif cov_alpha >= 0.90:
        tier = "describe with MCSE and width"
    elif cov_alpha >= 0.85:
        tier = "check closely"
    else:
        tier = "severe undercoverage"
    if avail_rate is not None and avail_rate < 0.95:
        tier += " (low availability)"
    return tier


def summarize_method(records, method, truth_val, cpu_key):
    """Summarize one (condition, method, truth) cell. Only used in formal mode or negctl(d)."""
    counts = Counter()
    unavail_reasons = Counter()
    avail_recs = []
    executed_recs = []
    cpus = []
    for rec in records:
        m = rec.get(method, {"status": "unrun"})
        st = m.get("status", "unrun")
        counts[st] += 1
        if st in ("available", "unavailable"):
            executed_recs.append(rec)
            if cpu_key in rec and rec[cpu_key] is not None:
                cpus.append(float(rec[cpu_key]))
        if st == "unavailable":
            unavail_reasons[str(m.get("reason", "unknown"))] += 1
        elif st == "available":
            avail_recs.append(m)

    n_exec = len(executed_recs)
    n_avail = len(avail_recs)
    avail_rate = (n_avail / n_exec) if n_exec > 0 else None

    if n_avail > 0:
        covered = sum(1 for m in avail_recs if m["lower"] <= truth_val <= m["upper"])
        miss_upper = sum(1 for m in avail_recs if truth_val > m["upper"])
        miss_lower = sum(1 for m in avail_recs if truth_val < m["lower"])
        cov_alpha = covered / n_avail
        wilson_alpha = wilson_ci(covered, n_avail)
        mcse_alpha = math.sqrt(cov_alpha * (1.0 - cov_alpha) / n_avail)
        widths = [m["upper"] - m["lower"] for m in avail_recs]
        mean_width = float(np.mean(widths))
        pts = np.array([m["point"] for m in avail_recs], dtype=float)
        bias = float(np.mean(pts - truth_val))
        rmse = float(np.sqrt(np.mean((pts - truth_val) ** 2)))
        miss_upper_rate = miss_upper / n_avail
        miss_lower_rate = miss_lower / n_avail
    else:
        covered = miss_upper = miss_lower = 0
        cov_alpha = mcse_alpha = mean_width = bias = rmse = miss_upper_rate = miss_lower_rate = None
        wilson_alpha = [None, None]

    if n_exec > 0:
        cov_beta = covered / n_exec
        wilson_beta = wilson_ci(covered, n_exec)
        mcse_beta = math.sqrt(cov_beta * (1.0 - cov_beta) / n_exec)
        unavail_rate = counts["unavailable"] / n_exec
    else:
        cov_beta = mcse_beta = unavail_rate = None
        wilson_beta = [None, None]

    return {
        "counts": dict(counts),
        "n_executed": n_exec,
        "n_available": n_avail,
        "availability_rate": avail_rate,
        "unavailable_rate": unavail_rate,
        "unavailable_reasons": dict(unavail_reasons),
        "covered": covered,
        "coverage_alpha": cov_alpha,
        "wilson_alpha": wilson_alpha,
        "mcse_alpha": mcse_alpha,
        "coverage_beta": cov_beta,
        "wilson_beta": wilson_beta,
        "mcse_beta": mcse_beta,
        "tier": coverage_tier(cov_alpha, n_avail, avail_rate),
        "mean_width": mean_width,
        "miss_upper_rate": miss_upper_rate,
        "miss_lower_rate": miss_lower_rate,
        "point_bias": bias,
        "point_rmse": rmse,
        "mean_cpu_seconds": float(np.mean(cpus)) if cpus else None,
    }


def summarize_common_subset(records, methods, truth_val):
    common = [
        rec for rec in records
        if all(rec.get(m, {}).get("status") == "available" for m in methods)
    ]
    n_common = len(common)
    cov_by_method = {}
    cov_flags = {}
    for m in methods:
        flags = [rec[m]["lower"] <= truth_val <= rec[m]["upper"] for rec in common]
        cov_flags[m] = flags
        cov_by_method[m] = (sum(flags) / n_common) if n_common > 0 else None

    discordant = {}
    for i in range(len(methods)):
        for j in range(i + 1, len(methods)):
            m1, m2 = methods[i], methods[j]
            m1_only = sum(1 for a, b in zip(cov_flags[m1], cov_flags[m2]) if a and not b)
            m2_only = sum(1 for a, b in zip(cov_flags[m1], cov_flags[m2]) if (not a) and b)
            discordant[f"{m1}_vs_{m2}"] = {
                f"{m1}_only": m1_only,
                f"{m2}_only": m2_only,
            }
    return {"n_common": n_common, "coverage": cov_by_method, "discordant": discordant}


def bootstrap_flag(method_summaries):
    """True if all 3 methods (D1, D2, PS) have alpha coverage < 0.90 AND Wilson upper < 0.93."""
    checked = []
    skipped = []
    for m in ("D1", "D2", "PS"):
        s = method_summaries[m]
        if s["n_available"] == 0:
            skipped.append(m)
        else:
            checked.append((m, s["coverage_alpha"], s["wilson_alpha"][1]))
    if not checked:
        return {"flagged": False, "note": "all_methods_zero_available", "skipped": skipped}
    flagged = all(cov < 0.90 and up < 0.93 for _, cov, up in checked)
    return {
        "flagged": flagged,
        "checked_methods": [x[0] for x in checked],
        "skipped_methods": skipped,
    }


def aggregate_formal(records_by_k, truths_by_k, settings):
    """Aggregate the full interval comparison results."""
    out = {}
    for cond in settings["conditions"]:
        k = cond["k"]
        recs = records_by_k.get(k, [])
        methods = ["D1", "D2", "PS"] if cond["part"] == "L" else ["interval_a", "D1", "D2", "PS"]
        cpu_map = {"interval_a": "cpu_cov", "D1": "cpu_d1", "D2": "cpu_d2", "PS": "cpu_ps"}
        pre_counts = Counter(r.get("pre_class", "unknown") for r in recs)
        cond_out = {"k": k, "part": cond["part"], "pre_class_counts": dict(pre_counts), "truths": {}}
        for tname, tval in truths_by_k.get(k, {}).items():
            ms = {m: summarize_method(recs, m, tval, cpu_map[m]) for m in methods}
            cond_out["truths"][tname] = {
                "truth_value": tval,
                "methods": ms,
                "common_subset": summarize_common_subset(recs, methods, tval),
                "bootstrap_flag": bootstrap_flag(ms),
            }
        out[str(k)] = cond_out
    return out



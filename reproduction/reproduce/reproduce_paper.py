"""Recompute the listed numerical summaries, figure data, and preview PDFs."""
from __future__ import annotations

import copy
import csv
import json
import math
import re
import sys
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from scipy.optimize import brentq
from scipy.special import ndtr, ndtri
from scipy.stats import nct, norm, t as student_t

PKG_ROOT = Path(__file__).resolve().parents[1]
RESULTS_DIR = PKG_ROOT / "results"
DATA_DIR = PKG_ROOT / "data"
OUTPUT_DIR = PKG_ROOT / "output"
FIG_DIR = OUTPUT_DIR / "figures"

Z_99 = float(ndtri(0.995))


def wilson99(k: int | np.ndarray, n: int | np.ndarray) -> tuple[np.ndarray, np.ndarray]:
    """Closed 99% Wilson binomial interval (z = Phi^{-1}(.995))."""
    k_arr = np.asarray(k, dtype=float)
    n_arr = np.asarray(n, dtype=float)
    p = k_arr / n_arr
    z2 = Z_99 * Z_99
    denom = 1.0 + z2 / n_arr
    center = (p + z2 / (2.0 * n_arr)) / denom
    half = Z_99 * np.sqrt(p * (1.0 - p) / n_arr + z2 / (4.0 * n_arr * n_arr)) / denom
    return center - half, center + half


def wilson99_scalar(k: int, n: int) -> tuple[float, float]:
    lo, hi = wilson99(k, n)
    return float(lo), float(hi)


def calibration_k(d_s: float, nr: int, nf: int) -> float:
    """Two-sided pooled-variance t power evaluated at D_s."""
    df = nr + nf - 2
    crit = float(student_t.ppf(0.975, df))
    nc = d_s * math.sqrt(nr * nf / (nr + nf))
    return float(nct.sf(crit, df, nc) + nct.sf(crit, df, -nc))


def solve_d_tol(nr: int, nf: int, e: float) -> float:
    """Solve K(D_s, nr, nf) = e for D_s >= 0."""
    return float(brentq(lambda d: calibration_k(d, nr, nf) - e, 0.0, 20.0, xtol=1e-12))


def write_dict_csv(path: Path, fieldnames: list[str], rows: list[dict]) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w", encoding="utf-8", newline="") as f:
        w = csv.DictWriter(f, fieldnames=fieldnames)
        w.writeheader()
        for r in rows:
            w.writerow({k: repr(v) if isinstance(v, float) else v for k, v in r.items()})


def compute_tse_summaries() -> dict[str, float | int]:
    package = str(PKG_ROOT.parent / "ordinvrisk-app")
    sys.path.insert(0, package)
    try:
        from ordinvrisk import evaluate
    finally:
        sys.path.remove(package)

    tse_dir = RESULTS_DIR / "tse_helpful"
    params_base = json.loads((tse_dir / "params_base.json").read_text(encoding="utf-8"))
    metrics = ("D_s", "D_u", "K", "original", "corrected", "D_tol")
    noninvariant = {}
    with (tse_dir / "results.csv").open(encoding="utf-8", newline="") as stream:
        for row in csv.DictReader(stream):
            params = copy.deepcopy(params_base)
            item = int(row["item"])
            nr, nf = int(row["n_r"]), int(row["n_f"])
            if item:
                params["theta_f"][item - 1] = float(row["theta_f"])
            calculated = evaluate(params, nr, nf)
            for metric in metrics:
                if not abs(calculated[metric] - float(row[metric])) <= 1e-12:
                    raise ValueError(f"Tse row {item}, {row['theta_f']}, {nr}, {nf}: {metric} differs")
            if item:
                key = (item, float(row["theta_f"]), nr, nf)
                if key in noninvariant:
                    raise ValueError(f"Duplicate Tse condition: {key}")
                noninvariant[key] = calculated["corrected"]
    if len(noninvariant) != 70:
        raise ValueError(f"Expected 70 noninvariance conditions, found {len(noninvariant)}")
    # The reported example varies one focal variance at a time with ratio 2.25.
    original_sizes = [noninvariant[item, 2.25, 60, 150] for item in range(1, 8)]
    balanced = [noninvariant[item, 2.25, 1000, 1000] for item in range(1, 8)]
    with (tse_dir / "mc.csv").open(encoding="utf-8", newline="") as stream:
        mc_rows = list(csv.DictReader(stream))
    if len(mc_rows) != 11:
        raise ValueError(f"Expected 11 Tse Monte Carlo checks, found {len(mc_rows)}")
    return {
        "original_sizes.corrected.min": min(original_sizes),
        "original_sizes.corrected.max": max(original_sizes),
        "n1000.corrected.max": max(balanced),
        "mc.inside_99": sum(row["in_ci"] == "True" for row in mc_rows),
    }


def compute_all_numbers() -> tuple[list[dict], dict[str, list[dict]]]:
    records: list[dict] = []

    def add(qid: str, location: str, val: float | int) -> None:
        records.append({"id": qid, "location": location, "value": repr(float(val)) if isinstance(val, float) else str(int(val))})

    # --- Design space metadata ---
    meta_df = pd.read_csv(RESULTS_DIR / "validation/design_space_meta.csv")
    add("design.full_size", "Section 4 / Table 1", int(meta_df.loc[0, "full_design_size"]))
    add("calibration.pool_size", "Table 1", int(meta_df.loc[0, "calibration_pool_size"]))
    add("pooled.pool_size", "Table 1 / Section 4 (Pooled-variance t test)", int(meta_df.loc[0, "pooled_remaining_size"]))

    # --- Theoretical MCSE reference values ---
    add("theory.mcse_05", "Table 1 / Section 4 (Error distribution)", math.sqrt(0.05 * 0.95 / 10000.0))
    add("theory.mcse_10", "Table 1 / Section 4 (Error distribution)", math.sqrt(0.10 * 0.90 / 10000.0))
    add("theory.recovery_cov_mcse", "Section 4 (Recovery)", math.sqrt(0.885 * 0.115 / 100.0))
    add("theory.plugin_cov_mcse", "Section 5 (Accuracy of estimated risk)", math.sqrt(0.95 * 0.05 / 500.0))

    # --- 1. Equal-group validation (100 conditions) ---
    eq = pd.read_csv(RESULTS_DIR / "validation/equal_groups_conditions.csv")
    eq_lo, eq_hi = wilson99(eq["mc_welch_rejected"], eq["mc_R"])
    eq_rate = eq["mc_welch_rejected"] / eq["mc_R"]
    eq_in = (eq["original_welch"] >= eq_lo) & (eq["original_welch"] <= eq_hi)
    add("equal_groups.completed", "Table 1 / Section 4 (Original approximation, equal groups)", len(eq))
    add("equal_groups.original.inside", "Section 4 (Original approximation, equal groups)", int(eq_in.sum()))
    add("equal_groups.original.max_diff", "Section 4 (Original approximation, equal groups)", float(np.max(np.abs(eq["original_welch"] - eq_rate))))

    # --- 2. Full-design validation (200 conditions) ---
    fd = pd.read_csv(RESULTS_DIR / "validation/full_design_conditions.csv")
    fd_lo, fd_hi = wilson99(fd["mc_welch_rejected"], fd["mc_R"])
    fd_rate = fd["mc_welch_rejected"] / fd["mc_R"]
    fd_orig_in = (fd["original_welch"] >= fd_lo) & (fd["original_welch"] <= fd_hi)
    fd_corr_in = (fd["corrected_welch"] >= fd_lo) & (fd["corrected_welch"] <= fd_hi)
    fd_small = (fd["nr"] == 30) & (np.isclose(fd["ratio"], 0.5))

    add("full_design.completed", "Abstract / Table 1 / Section 4 / Figure 4 caption", len(fd))
    add("full_design.corrected.inside", "Abstract / Section 4 / Figure 4 caption", int(fd_corr_in.sum()))
    add("full_design.corrected.max_diff", "Abstract / Section 4 / Section 7.1", float(np.max(np.abs(fd["corrected_welch"] - fd_rate))))
    add("full_design.original.inside", "Section 4 / Figure 4 caption", int(fd_orig_in.sum()))
    add("full_design.original.max_diff", "Section 4 (Skewness-corrected approximation)", float(np.max(np.abs(fd["original_welch"] - fd_rate))))
    add("full_design.small_unbalanced.count", "Section 4 (Skewness-corrected approximation)", int(fd_small.sum()))
    add("full_design.small_unbalanced.corrected.inside", "Section 4 (Skewness-corrected approximation)", int((fd_corr_in & fd_small).sum()))
    add("full_design.small_unbalanced.original.inside", "Section 4 (Skewness-corrected approximation)", int((fd_orig_in & fd_small).sum()))

    # Error distribution on full-design grid (in percentage points)
    mc_var_pp2 = float(np.mean(fd_rate * (1.0 - fd_rate) / fd["mc_R"])) * 10000.0
    for name, col in (("corrected", "corrected_welch"), ("original", "original_welch")):
        diff_pp = (fd[col] - fd_rate) * 100.0
        mae = float(np.mean(np.abs(diff_pp)))
        rmse = float(np.sqrt(np.mean(diff_pp ** 2)))
        bias = float(np.mean(diff_pp))
        res_mse = float(np.mean(diff_pp ** 2)) - mc_var_pp2
        res_rmse = math.sqrt(max(res_mse, 0.0))
        add(f"full_design.{name}.mae_pp", "Section 4 (Error distribution)", mae)
        add(f"full_design.{name}.rmse_pp", "Section 4 (Error distribution)", rmse)
        add(f"full_design.{name}.bias_pp", "Section 4 (Error distribution)", bias)
        add(f"full_design.{name}.res_mse_pp2", "Section 4 (Error distribution)", res_mse)
        add(f"full_design.{name}.res_rmse_pp", "Section 4 (Error distribution)", res_rmse)

    # Figure 4 data (matches full-design grid)
    fig4_rows = []
    for i, r in fd.iterrows():
        fig4_rows.append({
            "ordinal": int(r["ordinal"]),
            "full_grid_id": int(r["full_grid_id"]),
            "original": float(r["original_welch"]),
            "corrected": float(r["corrected_welch"]),
            "mc_rate": float(fd_rate.iloc[i]),
            "lo99": float(fd_lo[i]),
            "hi99": float(fd_hi[i]),
            "inside_original": bool(fd_orig_in.iloc[i]),
            "inside_corrected": bool(fd_corr_in.iloc[i]),
            "small_unbalanced": bool(fd_small.iloc[i]),
        })

    # --- 3. Development set (200 conditions) ---
    dev = pd.read_csv(RESULTS_DIR / "validation/development_conditions.csv")
    dev_rate = dev["mc_welch_rejected"] / dev["mc_R"]
    add("development.completed", "Table 1", len(dev))
    add("development.corrected.max_diff", "Section 4 (Skewness-corrected approximation)", float(np.max(np.abs(dev["corrected_welch"] - dev_rate))))

    # --- 4. Calibration grid (200 conditions) ---
    cal = pd.read_csv(RESULTS_DIR / "validation/calibration_conditions.csv")
    cal_lo, cal_hi = wilson99(cal["mc_welch_rejected"], cal["mc_R"])
    cal_rate = cal["mc_welch_rejected"] / cal["mc_R"]
    cal_inf = ~((cal_lo <= 0.10) & (0.10 <= cal_hi))
    cal_k_ok = (cal["K"] > 0.10) == (cal_rate > 0.10)
    cal_corr_ok = (cal["corrected_welch"] > 0.10) == (cal_rate > 0.10)
    cal_small = (cal["nr"] == 30) & (np.isclose(cal["ratio"], 0.5))

    inf_n = int(cal_inf.sum())
    k_ok_n = int((cal_inf & cal_k_ok).sum())
    k_err_n = inf_n - k_ok_n
    k_err_small = int((cal_inf & (~cal_k_ok) & cal_small).sum())
    small_inf_n = int((cal_inf & cal_small).sum())
    small_ok_n = int((cal_inf & cal_k_ok & cal_small).sum())
    pos_class = int((cal_inf & (cal_rate > 0.10)).sum())
    maj_base = max(pos_class, inf_n - pos_class) / inf_n

    add("calibration.completed", "Table 1 / Section 4 (Calibration formula)", len(cal))
    add("calibration.informative_n", "Section 4 (Calibration formula)", inf_n)
    add("calibration.K.consistent", "Section 4 (Calibration formula)", k_ok_n)
    add("calibration.K.agreement", "Abstract / Section 4 (Calibration formula)", k_ok_n / inf_n)
    add("calibration.majority_baseline", "Section 4 (Calibration formula)", maj_base)
    add("calibration.small_unbalanced.errors", "Section 4 (Calibration formula)", k_err_small)
    add("calibration.total_errors", "Section 4 (Calibration formula)", k_err_n)
    add("calibration.small_unbalanced.agreement", "Section 4 / Section 7.4", small_ok_n / small_inf_n)
    add("calibration.corrected.consistent", "Section 4 (Calibration formula)", int((cal_inf & cal_corr_ok).sum()))

    # Error distribution on calibration grid (K vs Welch and K vs pooled)
    ec = pd.read_csv(RESULTS_DIR / "validation/error_distribution_calibration.csv")
    ec_w_rate = ec["mc_welch_rejected"] / ec["mc_R"]
    ec_p_rate = ec["mc_pooled_rejected"] / ec["mc_R"]
    ec_p_lo, ec_p_hi = wilson99(ec["mc_pooled_rejected"], ec["mc_R"])
    ec_p_inf = ~((ec_p_lo <= 0.10) & (0.10 <= ec_p_hi))
    ec_p_ok = (ec["K"] > 0.10) == (ec_p_rate > 0.10)
    add("calibration.K_welch.rmse_pp", "Section 4 (Error distribution)", float(np.sqrt(np.mean(((ec["K"] - ec_w_rate) * 100.0) ** 2))))
    add("calibration.K_pooled.rmse_pp", "Section 4 (Error distribution)", float(np.sqrt(np.mean(((ec["K"] - ec_p_rate) * 100.0) ** 2))))
    add("calibration.pooled.K_consistent", "Section 4 (Error distribution)", int((ec_p_inf & ec_p_ok).sum()))

    # --- 5. Pooled-variance t test (200 conditions) ---
    pl = pd.read_csv(RESULTS_DIR / "validation/pooled_conditions.csv")
    pl_lo, pl_hi = wilson99(pl["mc_pooled_rejected"], pl["mc_R"])
    pl_rate = pl["mc_pooled_rejected"] / pl["mc_R"]
    pl_sel_in = (pl["selected_pooled"] >= pl_lo) & (pl["selected_pooled"] <= pl_hi)
    pl_orig_in = (pl["original_pooled"] >= pl_lo) & (pl["original_pooled"] <= pl_hi)
    pl_norm_in = (pl["normal_satt_pooled"] >= pl_lo) & (pl["normal_satt_pooled"] <= pl_hi)
    pl_half = np.isclose(pl["ratio"], 0.5)

    add("pooled.completed", "Abstract / Table 1 / Section 4 / Section 7.1", len(pl))
    add("pooled.selected.inside", "Abstract / Section 4 / Section 7.1", int(pl_sel_in.sum()))
    add("pooled.selected.max_diff", "Section 4 (Pooled-variance t test)", float(np.max(np.abs(pl["selected_pooled"] - pl_rate))))
    add("pooled.original.inside", "Section 4 (Pooled-variance t test)", int(pl_orig_in.sum()))
    add("pooled.original.max_diff", "Section 4 (Pooled-variance t test)", float(np.max(np.abs(pl["original_pooled"] - pl_rate))))
    add("pooled.normal_satt.inside", "Section 4 (Pooled-variance t test)", int(pl_norm_in.sum()))
    add("pooled.normal_satt.max_diff", "Section 4 (Pooled-variance t test)", float(np.max(np.abs(pl["normal_satt_pooled"] - pl_rate))))
    add("pooled.ratio05.count", "Section 4 (Pooled-variance t test)", int(pl_half.sum()))
    add("pooled.ratio05.selected.inside", "Section 4 (Pooled-variance t test)", int((pl_sel_in & pl_half).sum()))
    add("pooled.ratio05.original.inside", "Section 4 (Pooled-variance t test)", int((pl_orig_in & pl_half).sum()))

    for stage in ("selection", "sealed"):
        candidates = pd.read_csv(RESULTS_DIR / f"validation/pooled_{stage}_candidates.csv")
        lower, upper = wilson99(candidates["mc_pooled_rejected"], candidates["mc_trials"])
        observed = candidates["mc_pooled_rejected"] / candidates["mc_trials"]
        methods = ("i", "ii") if stage == "selection" else ("i", "iii")
        counts, errors = {}, {}
        for method in methods:
            estimates = candidates[f"candidate_{method}"]
            counts[method] = int(((lower <= estimates) & (estimates <= upper)).sum())
            errors[method] = float((estimates - observed).abs().max())
        where = "Section 4 (Pooled-variance t test)"
        if stage == "selection":
            for method in methods:
                add(f"pooled.selection.{method}.inside", where, counts[method])
                add(f"pooled.selection.{method}.max_diff", where, errors[method])
        else:
            add("pooled.unselected.inside", where, min(counts.values()))
            add("pooled.unselected.max_diff", where, max(errors.values()))

    # --- 6. Parameter recovery (76 configurations, 7,600 replications) ---
    sh = pd.read_csv(RESULTS_DIR / "recovery/shape_summary.csv")
    reps = pd.read_csv(RESULTS_DIR / "recovery/replications.csv")
    # Recompute per-shape risk metrics from per-replication table
    rep_stats = {}
    for sid, grp in reps.groupby("shape"):
        usable = grp[grp["satisfies_rules"] == True]
        avail = usable[usable["risk_available"] == True]
        bias_arr = avail["risk_point"] - avail["risk_truth"]
        cov = ((avail["risk_ci_lo"] <= avail["risk_truth"]) & (avail["risk_truth"] <= avail["risk_ci_hi"])).mean()
        rep_stats[int(sid)] = {
            "completed": len(grp),
            "m": len(usable),
            "risk_available_count": len(avail),
            "risk_mean_bias": float(bias_arr.mean()),
            "risk_rmse": float(np.sqrt(np.mean(bias_arr ** 2))),
            "risk_coverage": float(cov),
        }

    sh["reliable"] = sh["clause_a"] & sh["clause_b"] & sh["clause_c"] & sh["clause_d"] & sh["clause_e"]
    sh["m_rep"] = sh["shape"].map(lambda s: rep_stats[int(s)]["m"])
    sh["risk_avail_rep"] = sh["shape"].map(lambda s: rep_stats[int(s)]["risk_available_count"])
    sh["risk_bias_rep"] = sh["shape"].map(lambda s: rep_stats[int(s)]["risk_mean_bias"])
    sh["risk_rmse_rep"] = sh["shape"].map(lambda s: rep_stats[int(s)]["risk_rmse"])
    sh["risk_cov_rep"] = sh["shape"].map(lambda s: rep_stats[int(s)]["risk_coverage"])

    unrel = sh[~sh["reliable"]]
    low_cov = sh[~sh["clause_e_cov_ok"]]
    nr1000 = sh[sh["nr"] == 1000]
    cov_se = np.sqrt(sh["risk_cov_rep"] * (1.0 - sh["risk_cov_rep"]) / sh["risk_avail_rep"])

    add("recovery.n_shapes", "Table 1 / Section 4 / Section 7.4", len(sh))
    add("recovery.reliable_count", "Section 4 (Recovery)", int(sh["reliable"].sum()))
    add("recovery.unreliable_count", "Section 4 (Recovery)", int((~sh["reliable"]).sum()))
    add("recovery.nr1000.reliable_count", "Section 4 (Recovery)", int(nr1000["reliable"].sum()))
    add("recovery.nr1000.cov_min", "Section 4 (Recovery)", float(nr1000["risk_cov_rep"].min()))
    add("recovery.nr1000.cov_max", "Section 4 (Recovery)", float(nr1000["risk_cov_rep"].max()))
    add("recovery.nr200.count", "Section 7.4", int((sh["nr"] == 200).sum()))
    add("recovery.unrel.J3", "Section 4 (Recovery)", int((unrel["J"] == 3).sum()))
    add("recovery.unrel.J5", "Section 4 (Recovery)", int((unrel["J"] == 5).sum()))
    add("recovery.unrel.J10", "Section 4 (Recovery)", int((unrel["J"] == 10).sum()))
    add("recovery.unrel.ratio05", "Section 4 (Recovery)", int(np.isclose(unrel["nf"] / unrel["nr"], 0.5).sum()))
    add("recovery.low_cov.count", "Section 4 / Section 7.4", int(len(low_cov)))
    add("recovery.low_cov.min", "Section 4 / Section 7.4", float(low_cov["risk_cov_rep"].min()))
    add("recovery.low_cov.max", "Section 4 (Recovery)", float(low_cov["risk_cov_rep"].max()))
    add("recovery.fail_a_only", "Section 4 (Recovery)", int(((~sh["clause_a"]) & sh["clause_e_cov_ok"]).sum()))
    add("recovery.fail_a_and_e_cov", "Section 4 (Recovery)", int(((~sh["clause_a"]) & (~sh["clause_e_cov_ok"])).sum()))
    add("recovery.m_shape6", "Section 4 (Recovery)", int(sh.loc[sh["shape"] == 6, "m_rep"].iloc[0]))
    add("recovery.m_shape0", "Section 4 (Recovery)", int(sh.loc[sh["shape"] == 0, "m_rep"].iloc[0]))
    add("recovery.total_failed_fits", "Section 4 (Recovery)", int((reps["satisfies_rules"] == False).sum()))
    add("recovery.total_fits", "Section 4 (Recovery)", int(len(reps)))
    add("recovery.low_cov.within_1se", "Section 4 (Recovery)", int(((~sh["clause_e_cov_ok"]) & (sh["risk_cov_rep"] >= 0.885 - cov_se)).sum()))
    add("recovery.reliable.within_1se", "Section 4 (Recovery)", int((sh["reliable"] & (sh["risk_cov_rep"] <= 0.885 + cov_se)).sum()))
    add("recovery.pos_bias_count", "Section 4 (Recovery)", int((sh["risk_bias_rep"] > 0).sum()))
    add("recovery.mean_bias", "Section 4 (Recovery)", float(sh["risk_bias_rep"].mean()))
    add("recovery.min_bias", "Section 4 (Recovery)", float(sh["risk_bias_rep"].min()))
    add("recovery.max_bias", "Section 4 (Recovery)", float(sh["risk_bias_rep"].max()))
    add("recovery.min_rmse", "Section 4 (Recovery)", float(sh["risk_rmse_rep"].min()))
    add("recovery.max_rmse", "Section 4 (Recovery)", float(sh["risk_rmse_rep"].max()))

    # --- 7. Robustness: local dependence (100 conditions x 4 rho) ---
    ld = pd.read_csv(RESULTS_DIR / "validation/robustness_local_dependence.csv")
    ld_lo, ld_hi = wilson99(ld["mc_welch_rejected"], ld["mc_R"])
    ld_rate = ld["mc_welch_rejected"] / ld["mc_R"]
    ld["a_in"] = (ld["true_model_corrected"] >= ld_lo) & (ld["true_model_corrected"] <= ld_hi)
    ld["b_in"] = (ld["ignore_dep_corrected"] >= ld_lo) & (ld["ignore_dep_corrected"] <= ld_hi)
    ld["a_diff"] = np.abs(ld["true_model_corrected"] - ld_rate)
    ld["b_diff"] = np.abs(ld["ignore_dep_corrected"] - ld_rate)

    add("local_dep.n_cond", "Section 4 (Robustness: local dependence)", int((ld["rho"] == 0.0).sum()))
    for idx, rho_v in enumerate((0.0, 0.1, 0.2, 0.3)):
        sub = ld[np.isclose(ld["rho"], rho_v)]
        add(f"local_dep.true_corr.rho{idx}.inside", "Section 4 (Robustness: local dependence)", int(sub["a_in"].sum()))
        add(f"local_dep.ignore_corr.rho{idx}.inside", "Section 4 (Robustness: local dependence)", int(sub["b_in"].sum()))
        if idx > 0:
            add(f"local_dep.ignore_corr.rho{idx}.max_diff", "Section 4 (Robustness: local dependence)", float(sub["b_diff"].max()))
    add("local_dep.true_corr.max_diff", "Section 4 (Robustness: local dependence)", float(ld["a_diff"].max()))

    # Variance increase at rho = 0.3 relative to rho = 0.0
    ld0 = ld[np.isclose(ld["rho"], 0.0)].set_index("ordinal")
    ld3 = ld[np.isclose(ld["rho"], 0.3)].set_index("ordinal")
    var_inc_r = float((ld3["variance_r_true"] / ld0["variance_r_true"]).max() - 1.0)
    var_inc_f = float((ld3["variance_f_true"] / ld0["variance_f_true"]).max() - 1.0)
    add("local_dep.var_inc_rho3_max", "Section 4 (Robustness: local dependence)", max(var_inc_r, var_inc_f))

    # --- 8. Robustness: logit link and skew-normal latent (300 conditions) ---
    rb = pd.read_csv(RESULTS_DIR / "validation/robustness_link_latent.csv")
    rb_lo, rb_hi = wilson99(rb["mc_welch_rejected"], rb["mc_R"])
    rb_rate = rb["mc_welch_rejected"] / rb["mc_R"]
    rb["a_in"] = (rb["true_model_corrected"] >= rb_lo) & (rb["true_model_corrected"] <= rb_hi)
    rb["b_in"] = (rb["misspecified_corrected"] >= rb_lo) & (rb["misspecified_corrected"] <= rb_hi)
    rb["a_diff"] = np.abs(rb["true_model_corrected"] - rb_rate)
    rb["b_diff"] = np.abs(rb["misspecified_corrected"] - rb_rate)

    b_insides = []
    b_max_diffs = []
    for mdl in ("L", "S", "LS"):
        sub = rb[rb["model"] == mdl]
        add(f"robust_ll.{mdl}.true_corr.inside", "Section 4 (Robustness: logit/skew)", int(sub["a_in"].sum()))
        add(f"robust_ll.{mdl}.denom", "Section 4 (Robustness: logit/skew)", int(len(sub)))
        b_insides.append(int(sub["b_in"].sum()))
        b_max_diffs.append(float(sub["b_diff"].max()))
    add("robust_ll.true_corr.max_diff", "Section 4 (Robustness: logit/skew)", float(rb["a_diff"].max()))
    add("robust_ll.misspec_corr.min_inside", "Section 4 (Robustness: logit/skew)", min(b_insides))
    add("robust_ll.misspec_corr.max_inside", "Section 4 (Robustness: logit/skew)", max(b_insides))
    add("robust_ll.misspec_corr.denom", "Section 4 (Robustness: logit/skew)", 100)
    add("robust_ll.misspec_corr.min_max_diff", "Section 4 (Robustness: logit/skew)", min(b_max_diffs))
    add("robust_ll.misspec_corr.max_max_diff", "Section 4 / Section 7.4", max(b_max_diffs))

    # --- 9. bfi dataset counts ---
    bfi_raw = pd.read_csv(DATA_DIR / "bfi.csv")
    item_cols = [c for c in bfi_raw.columns if re.fullmatch(r"[ACENO][1-5]", c)]
    add("bfi.n_rows", "Section 5", len(bfi_raw))
    add("bfi.n_items", "Section 5", len(item_cols))
    add("bfi.n_scales", "Section 5 / Figure 5 caption", len({c[0] for c in item_cols}))

    # --- 10. bfi Table 2 & Figure 5 ---
    be = pd.read_csv(RESULTS_DIR / "bfi/scale_estimates.csv")
    fig5_rows = []
    for _, r in be.iterrows():
        sc = str(r["scale"])
        k_mc = int(r["mc_rejected"])
        n_mc = int(r["mc_R"])
        mc_rate = k_mc / n_mc
        mc_lo, mc_hi = wilson99_scalar(k_mc, n_mc)
        add(f"bfi.{sc}.nr", "Section 1 / Table 2 / Section 5", int(r["nr"]))
        add(f"bfi.{sc}.nf", "Section 1 / Table 2 / Section 5", int(r["nf"]))
        add(f"bfi.{sc}.D_s", "Table 2 / Section 6.3", float(r["D_s"]))
        add(f"bfi.{sc}.D_u", "Abstract / Section 1 / Table 2 / Section 6.3", float(r["D_u"]))
        add(f"bfi.{sc}.K", "Table 2 / Section 6.3", float(r["K"]))
        add(f"bfi.{sc}.original", "Table 2 / Section 6.3", float(r["original"]))
        add(f"bfi.{sc}.corrected", "Abstract / Section 1 / Table 2 / Section 5 / Section 6.3", float(r["corrected"]))
        add(f"bfi.{sc}.delta_lo", "Abstract / Section 1 / Table 2 / Section 6.3", float(r["delta_ci_lo"]))
        add(f"bfi.{sc}.delta_hi", "Abstract / Section 1 / Table 2 / Section 6.3", float(r["delta_ci_hi"]))
        add(f"bfi.{sc}.mc_rate", "Table 2 / Section 5", mc_rate)
        add(f"bfi.{sc}.mc_lo", "Table 2 / Section 5", mc_lo)
        add(f"bfi.{sc}.mc_hi", "Table 2 / Section 5", mc_hi)
        if sc == "A":
            add("bfi.D_tol_010", "Table 2 Note", float(r["D_tol"]))
            add("bfi.A.welch_p", "Section 5", float(r["observed_welch_p"]))
        if sc == "O":
            add("bfi.O.welch_p", "Section 5", float(r["observed_welch_p"]))
        fig5_rows.append({
            "scale": sc,
            "corrected": float(r["corrected"]),
            "delta_lo95": float(r["delta_ci_lo"]),
            "delta_hi95": float(r["delta_ci_hi"]),
            "mc_rate": mc_rate,
            "mc_lo99": mc_lo,
            "mc_hi99": mc_hi,
        })

    # --- 11. bfi parametric bootstrap (500 resamples) ---
    bt = pd.read_csv(RESULTS_DIR / "bfi/bootstrap_replications.csv")
    bt_a = bt[(bt["scale"] == "A") & (bt["fit_usable"] == True)]["corrected"].to_numpy(dtype=float)
    q_lo, q_hi = np.quantile(bt_a, [0.025, 0.975], method="linear")
    add("bfi.A.boot_m", "Section 5", len(bt_a))
    add("bfi.A.boot_lo", "Section 5", float(q_lo))
    add("bfi.A.boot_hi", "Section 5", float(q_hi))
    add("bfi.A.boot_p_gt_010", "Section 5", float(np.mean(bt_a > 0.10)))

    # --- 12. bfi latent variance sensitivity (M2) ---
    lv = pd.read_csv(RESULTS_DIR / "bfi/latent_variance_sensitivity.csv")
    add("bfi.M2.psi_min", "Section 5 (Sensitivity to focal latent variance)", float(lv["psi_f"].min()))
    add("bfi.M2.psi_max", "Section 5 (Sensitivity to focal latent variance)", float(lv["psi_f"].max()))
    lv_a = lv[lv["scale"] == "A"].iloc[0]
    lv_a_rate = int(lv_a["mc_welch_rejected"]) / int(lv_a["mc_R"])
    lv_a_lo, lv_a_hi = wilson99_scalar(int(lv_a["mc_welch_rejected"]), int(lv_a["mc_R"]))
    add("bfi.A.M2.corrected", "Section 5 (Sensitivity to focal latent variance)", float(lv_a["corrected"]))
    add("bfi.A.M2.mc_rate", "Section 5 (Sensitivity to focal latent variance)", lv_a_rate)
    add("bfi.A.M2.mc_lo", "Section 5 (Sensitivity to focal latent variance)", lv_a_lo)
    add("bfi.A.M2.mc_hi", "Section 5 (Sensitivity to focal latent variance)", lv_a_hi)
    lv_o = lv[lv["scale"] == "O"].iloc[0]
    add("bfi.O.M2.corrected", "Section 5 (Sensitivity to focal latent variance)", float(lv_o["corrected"]))
    lv_cen = lv[lv["scale"].isin(["C", "E", "N"])]
    add("bfi.CEN.M2.max_dev_05", "Section 5 (Sensitivity to focal latent variance)", float(np.max(np.abs(lv_cen["corrected"] - 0.05))))

    # --- 13. Plug-in risk accuracy (6 conditions x 500 datasets) ---
    pc = pd.read_csv(RESULTS_DIR / "bfi/plugin_accuracy_conditions.csv")
    pd_ds = pd.read_csv(RESULTS_DIR / "bfi/plugin_accuracy_datasets.csv")
    add("bfi.A.300.corrected", "Section 1 / Section 7.2", float(pc.loc[pc["condition"] == 1, "truth_approximation"].iloc[0]))
    add("plugin.n_datasets_per_cond", "Section 5 (Accuracy of estimated risk)", int((pd_ds["condition"] == 0).sum()))

    biases_i, rmses_i, covs_i, covs_ii = [], [], [], []
    cov_counts = {}
    for _, crow in pc.iterrows():
        cid = int(crow["condition"])
        t_app = float(crow["truth_approximation"])
        t_mc = int(crow["truth_mc_rejections"]) / int(crow["truth_mc_trials"])
        sub = pd_ds[(pd_ds["condition"] == cid) & (pd_ds["fit_usable"] == True) & (pd_ds["interval_a_available"] == True)]
        err_i = sub["point"] - t_app
        biases_i.append(float(err_i.mean()))
        rmses_i.append(float(np.sqrt(np.mean(err_i ** 2))))
        k_i = int(((sub["interval_a_lo"] <= t_app) & (t_app <= sub["interval_a_hi"])).sum())
        k_ii = int(((sub["interval_a_lo"] <= t_mc) & (t_mc <= sub["interval_a_hi"])).sum())
        n_sub = len(sub)
        covs_i.append(k_i / n_sub)
        covs_ii.append(k_ii / n_sub)
        cov_counts[cid] = (k_i, k_ii, n_sub)

    add("plugin.min_bias_i", "Section 5 (Accuracy of estimated risk)", min(biases_i))
    add("plugin.max_bias_i", "Section 5 (Accuracy of estimated risk)", max(biases_i))
    add("plugin.max_rmse_i", "Section 5 (Accuracy of estimated risk)", max(rmses_i))
    add("plugin.min_cov_i", "Section 5 (Accuracy of estimated risk)", min(covs_i))
    add("plugin.max_cov_i", "Section 5 (Accuracy of estimated risk)", max(covs_i))
    add("plugin.min_cov_mc", "Section 5 / Section 7.4", min(covs_ii))
    add("plugin.max_cov_mc", "Section 5 (Accuracy of estimated risk)", max(covs_ii))
    add("plugin.cond1.cov_i", "Section 5 (Accuracy of estimated risk)", cov_counts[1][0] / cov_counts[1][2])
    add("plugin.cond1.cov_ii", "Section 5 (Accuracy of estimated risk)", cov_counts[1][1] / cov_counts[1][2])
    add("plugin.cond2.cov_ii", "Section 5 (Accuracy of estimated risk)", cov_counts[2][1] / cov_counts[2][2])

    # --- 14. Latent mean comparison ---
    lm = pd.read_csv(RESULTS_DIR / "bfi/latent_mean_comparison.csv")
    lm_m1 = lm[lm["model"] == "M1"].set_index("scale")
    lm_m0 = lm[lm["model"] == "M0"].set_index("scale")
    for sc in "ACENO":
        add(f"bfi.{sc}.M1.alpha", "Section 5 (Latent mean comparison)", float(lm_m1.loc[sc, "alpha"]))
        add(f"bfi.{sc}.M1.SE", "Section 5 (Latent mean comparison)", float(lm_m1.loc[sc, "se"]))
    add("bfi.M1.LR_p_min", "Section 5 (Latent mean comparison)", float(lm_m1["lr_p"].min()))
    add("bfi.M1.LR_p_max", "Section 5 (Latent mean comparison)", float(lm_m1["lr_p"].max()))
    add("bfi.M1_M0.max_alpha_diff", "Section 5 (Latent mean comparison)", float(np.max(np.abs(lm_m1["alpha"] - lm_m0["alpha"]))))

    # --- 15. Software checks (Section 6) ---
    reg_df = pd.read_csv(RESULTS_DIR / "software_checks/r_python_regression.csv")
    add("software.reg.quantities", "Section 6.2", int(reg_df["actual_quantities"].sum()))
    add("software.reg.conditions", "Section 6.2", int(reg_df["retained"].sum()))
    add("software.reg.max_abs", "Section 6.2", float(reg_df["max_absolute"].max()))

    tut_df = pd.read_csv(RESULTS_DIR / "software_checks/tutorial_examples.csv")
    tut = {(r["example"], r["quantity"]): float(r["value"]) for _, r in tut_df.iterrows()}
    add("sec6_1.D_s", "Section 6.1", tut[("sec6_1_python", "D_s")])
    add("sec6_1.D_u", "Section 6.1", tut[("sec6_1_python", "D_u")])
    add("sec6_1.K", "Section 6.1", tut[("sec6_1_python", "K")])
    add("sec6_1.original", "Section 6.1", tut[("sec6_1_python", "original")])
    add("sec6_1.corrected", "Section 6.1", tut[("sec6_1_python", "corrected")])
    add("sec6_1.D_tol", "Section 6.1", tut[("sec6_1_python", "D_tol")])
    s61_k = int(round(tut[("sec6_1_python", "mc_rejected")]))
    s61_n = int(round(tut[("sec6_1_python", "mc_R")]))
    s61_lo, s61_hi = wilson99_scalar(s61_k, s61_n)
    add("sec6_1.mc.rejected", "Section 6.1", s61_k)
    add("sec6_1.mc.R", "Section 6.1", s61_n)
    add("sec6_1.mc.rate", "Section 6.1", s61_k / s61_n)
    add("sec6_1.mc.lo", "Section 6.1", s61_lo)
    add("sec6_1.mc.hi", "Section 6.1", s61_hi)
    add("sec6_1.cross.count", "Section 6.1", int(round(tut[("sec6_1_cross_lang", "n_compared")])))
    add("sec6_1.cross.max_rel", "Section 6.1", tut[("sec6_1_cross_lang", "max_rel_diff")])

    add("sec6_2.lavaan.D_s", "Section 6.2", tut[("sec6_2_lavaan_r", "D_s")])
    add("sec6_2.lavaan.D_u", "Section 6.2", tut[("sec6_2_lavaan_r", "D_u")])
    add("sec6_2.lavaan.K", "Section 6.2", tut[("sec6_2_lavaan_r", "K")])
    add("sec6_2.lavaan.corrected", "Section 6.2", tut[("sec6_2_lavaan_r", "corrected")])

    add("sec6_3.bfi.D_tol", "Section 6.3", tut[("sec6_3_bfi_python", "D_tol")])

    # --- 16. Figure 1 (closed-form item probabilities and expected score difference) ---
    lam = 1.0
    taus = [0.5, 1.0, 1.5]
    sd_r = math.sqrt(lam * lam + 1.0)
    sd_f = math.sqrt(lam * lam + 2.0)
    bounds = [-math.inf] + taus + [math.inf]
    probs_r = [float(ndtr(bounds[k + 1] / sd_r) - ndtr(bounds[k] / sd_r)) for k in range(4)]
    probs_f = [float(ndtr(bounds[k + 1] / sd_f) - ndtr(bounds[k] / sd_f)) for k in range(4)]
    ey_r = sum(k * probs_r[k] for k in range(4))
    ey_f = sum(k * probs_f[k] for k in range(4))
    fig1_rows = [
        {"quantity": f"P(Y={k})", "reference": probs_r[k], "focal": probs_f[k], "focal_minus_reference": probs_f[k] - probs_r[k]}
        for k in range(4)
    ] + [
        {"quantity": "E[Y]", "reference": ey_r, "focal": ey_f, "focal_minus_reference": ey_f - ey_r}
    ]
    add("fig1.expected_diff", "Figure 1 caption", ey_f - ey_r)

    # --- 17. Figure 3 (D_tol solved from K = e) ---
    nr_grid = [30, 50, 100, 200, 300, 500, 1000, 2000, 3000]
    ratios = [1, 0.5]
    e_levels = [0.1, 0.2]
    fig3_rows = []
    for nr_v in nr_grid:
        for ratio_v in ratios:
            nf_v = int(round(nr_v * ratio_v))
            for e_v in e_levels:
                dt = solve_d_tol(nr_v, nf_v, e_v)
                fig3_rows.append({
                    "nr": nr_v,
                    "nf": nf_v,
                    "nf_over_nr": ratio_v,
                    "e_probability": e_v,
                    "D_tol": dt,
                })
    add("fig3.D_tol_300_1_010", "Section 7.2", next(r["D_tol"] for r in fig3_rows if r["nr"] == 300 and r["nf_over_nr"] == 1 and abs(r["e_probability"] - 0.1) < 1e-12))
    add("fig3.D_tol_count", "Figure 3 caption", len(fig3_rows))
    add("fig3.nr_count", "Figure 3 caption", len(nr_grid))
    add("fig3.nr_min", "Figure 3 caption", min(nr_grid))
    add("fig3.nr_max", "Figure 3 caption", max(nr_grid))

    # --- 18. Figure C1 (closed-form binary-item worst threshold) ---
    appc_df = pd.read_csv(RESULTS_DIR / "appendix_c/binary_worst_threshold_params.csv")
    figc1_rows = []
    for _, r in appc_df.iterrows():
        lam_c = float(r["lambda_j"])
        tr_c = float(r["theta_r"])
        ratio_c = float(r["theta_f_over_theta_r"])
        tf_c = tr_c * ratio_c
        sr = math.sqrt(lam_c * lam_c + tr_c)
        sf = math.sqrt(lam_c * lam_c + tf_c)
        n_steps = int(round((float(r["tau_max"]) - float(r["tau_min"])) / float(r["tau_step"])))
        grid = np.linspace(float(r["tau_min"]), float(r["tau_max"]), n_steps + 1)
        # Match exact integer-divided grid -4.000 to 4.000
        if abs(float(r["tau_min"]) + 4.0) < 1e-12 and abs(float(r["tau_max"]) - 4.0) < 1e-12 and abs(float(r["tau_step"]) - 0.001) < 1e-12:
            grid = np.arange(-4000, 4001, dtype=float) / 1000.0
        curve = ndtr(grid / sr) - ndtr(grid / sf)
        star = sf * sr * math.sqrt(2.0 * math.log(sr / sf) / (sr * sr - sf * sf))
        val_star = float(ndtr(star / sr) - ndtr(star / sf))
        for tau_v, d_v in zip(grid, curve):
            figc1_rows.append({
                "theta_f_over_theta_r": ratio_c,
                "tau": float(tau_v),
                "Delta_probability": float(d_v),
                "tau_star_positive": float(star),
                "Delta_star_absolute": abs(val_star),
            })

    z95 = float(ndtri(0.975))
    p = k_ok_n / inf_n
    denom = 1.0 + z95**2 / inf_n
    center = (p + z95**2 / (2.0 * inf_n)) / denom
    half = z95 * math.sqrt(p * (1.0 - p) / inf_n + z95**2 / (4.0 * inf_n**2)) / denom
    add("calibration.K.agreement.wilson95.lo", "Section 4 (Calibration formula)", center - half)
    add("calibration.K.agreement.wilson95.hi", "Section 4 (Calibration formula)", center + half)
    free_ll = pd.read_csv(
        RESULTS_DIR / "bfi/latent_mean_comparison.csv",
        usecols=["scale", "model", "free_ll"],
        float_precision="round_trip",
    ).set_index(["scale", "model"])["free_ll"]
    for sc in "ACENO":
        # Compare the two residual-variance models with the latent mean free in both.
        lr_stat = 2.0 * (free_ll.loc[(sc, "M1")] - free_ll.loc[(sc, "M0")])
        add(f"bfi.{sc}.strict_invariance.LR", "Section 5 (Strict invariance, 5 df)", float(lr_stat))
    for key, value in compute_tse_summaries().items():
        add(f"tse_helpful.{key}", "Tse Helpful example", value)

    # --- 19. Additional pooled ratio=0.5 rescaled count ---
    add("pooled.ratio05.normal_satt.inside", "Section 4 (Pooled-variance t test)", int((pl_norm_in & pl_half).sum()))

    # --- 20. Group-specific loadings and thresholds (516 conditions) ---
    pi = pd.read_csv(RESULTS_DIR / "validation/partial_invariance_conditions.csv")
    pi_w_lo, pi_w_hi = wilson99(pi["mc_welch_rejected"], pi["mc_R"])
    pi_w_rate = pi["mc_welch_rejected"] / pi["mc_R"]
    pi_p_lo, pi_p_hi = wilson99(pi["mc_pooled_rejected"], pi["mc_R"])
    pi_p_rate = pi["mc_pooled_rejected"] / pi["mc_R"]
    pi["corr_in"] = (pi["corrected_welch"] >= pi_w_lo) & (pi["corrected_welch"] <= pi_w_hi)
    pi["orig_in"] = (pi["original_welch"] >= pi_w_lo) & (pi["original_welch"] <= pi_w_hi)
    pi["K_in"] = (pi["K"] >= pi_w_lo) & (pi["K"] <= pi_w_hi)
    pi["rescaled_in"] = (pi["rescaled_pooled"] >= pi_p_lo) & (pi["rescaled_pooled"] <= pi_p_hi)
    pi["corr_err_pp"] = np.abs(pi["corrected_welch"] - pi_w_rate) * 100.0
    pi["orig_err_pp"] = np.abs(pi["original_welch"] - pi_w_rate) * 100.0
    pi["K_err_pp"] = np.abs(pi["K"] - pi_w_rate) * 100.0
    pi["rescaled_err_pp"] = np.abs(pi["rescaled_pooled"] - pi_p_rate) * 100.0

    pi_main_ni = pi[(pi["grid"] == "main") & (pi["pattern"] != "P0")]
    pi_main_p0 = pi[(pi["grid"] == "main") & (pi["pattern"] == "P0")]
    pi_supp = pi[pi["grid"] == "supplementary"]

    add("validation.total_known_param_conditions", "Section 1", int(len(eq) + len(fd) + len(cal) + len(pl) + len(pi)))
    add("partial_inv.total_conditions", "Table 1 / Section 4 (Group-specific loadings and thresholds)", int(len(pi)))
    add("partial_inv.main_noninv.count", "Abstract / Section 4 / Section 7.1", int(len(pi_main_ni)))
    add("partial_inv.main_p0.count", "Section 4 / Section 7.1", int(len(pi_main_p0)))
    add("partial_inv.supp.count", "Section 4 (Group-specific loadings and thresholds)", int(len(pi_supp)))
    add("partial_inv.main_noninv.corrected.inside", "Abstract / Section 4 / Section 7.1", int(pi_main_ni["corr_in"].sum()))
    add("partial_inv.main_noninv.corrected.mae_pp", "Abstract / Section 4 / Section 7.1", float(pi_main_ni["corr_err_pp"].mean()))
    add("partial_inv.main_noninv.corrected.max_diff_pp", "Section 4 (Group-specific loadings and thresholds)", float(pi_main_ni["corr_err_pp"].max()))
    add("partial_inv.main_p0.corrected.inside", "Section 4 / Section 7.1", int(pi_main_p0["corr_in"].sum()))
    add("partial_inv.main_p0.corrected.mae_pp", "Section 4 / Section 7.1", float(pi_main_p0["corr_err_pp"].mean()))
    add("partial_inv.all.corrected.inside", "Section 4 (Group-specific loadings and thresholds)", int(pi["corr_in"].sum()))
    add("partial_inv.all.corrected.max_diff_pp", "Section 4 (Group-specific loadings and thresholds)", float(pi["corr_err_pp"].max()))
    add("partial_inv.main_noninv.original.mae_pp", "Section 4 (Group-specific loadings and thresholds)", float(pi_main_ni["orig_err_pp"].mean()))
    add("partial_inv.main_noninv.original.inside", "Section 4 (Group-specific loadings and thresholds)", int(pi_main_ni["orig_in"].sum()))
    add("partial_inv.main_noninv.K.mae_pp", "Section 4 / Section 7.4", float(pi_main_ni["K_err_pp"].mean()))
    add("partial_inv.main_noninv.K.inside", "Section 4 (Group-specific loadings and thresholds)", int(pi_main_ni["K_in"].sum()))
    add("partial_inv.all.K.max_diff_pp", "Section 4 / Section 7.4", float(pi["K_err_pp"].max()))
    add("partial_inv.all.corrected.cls10_misclass", "Section 4 (Group-specific loadings and thresholds)", int(((pi["corrected_welch"] >= 0.10) != (pi_w_rate >= 0.10)).sum()))
    add("partial_inv.all.original.cls10_misclass", "Section 4 (Group-specific loadings and thresholds)", int(((pi["original_welch"] >= 0.10) != (pi_w_rate >= 0.10)).sum()))
    add("partial_inv.all.K.cls10_misclass", "Section 4 / Section 7.4", int(((pi["K"] >= 0.10) != (pi_w_rate >= 0.10)).sum()))
    add("partial_inv.all.rescaled_pooled.inside", "Section 4 (Group-specific loadings and thresholds)", int(pi["rescaled_in"].sum()))
    add("partial_inv.all.rescaled_pooled.mae_pp", "Section 4 (Group-specific loadings and thresholds)", float(pi["rescaled_err_pp"].mean()))
    add("partial_inv.all.E_min_min", "Section 4 (Group-specific loadings and thresholds)", float(pi["E_min"].min()))
    add("partial_inv.all.alarm_count", "Section 4 (Group-specific loadings and thresholds)", int((pi["alarm"] == True).sum()))

    # --- 21. K error decomposition (200 calibration conditions) ---
    kd = pd.read_csv(RESULTS_DIR / "validation/calibration_error_decomposition.csv")
    kd_mc = kd["mc_welch_rejected"] / kd["mc_R"]
    add("k_decomp.step_ncp.mean_abs_pp", "Section 4 (Error distribution)", float(np.mean(np.abs(kd["K_delta"] - kd["K"]) * 100.0)))
    add("k_decomp.step_df.mean_abs_pp", "Section 4 (Error distribution)", float(np.mean(np.abs(kd["original_welch"] - kd["K_delta"]) * 100.0)))
    add("k_decomp.step_skew.mean_abs_pp", "Section 4 (Error distribution)", float(np.mean(np.abs(kd["corrected_welch"] - kd["original_welch"]) * 100.0)))
    add("k_decomp.K.mae_pp", "Section 4 (Error distribution)", float(np.mean(np.abs(kd["K"] - kd_mc) * 100.0)))
    add("k_decomp.original.mae_pp", "Section 4 (Error distribution)", float(np.mean(np.abs(kd["original_welch"] - kd_mc) * 100.0)))
    add("k_decomp.corrected.mae_pp", "Section 4 (Error distribution)", float(np.mean(np.abs(kd["corrected_welch"] - kd_mc) * 100.0)))

    # --- 22. Computing time benchmark (36 designs + design 32 repeat check) ---
    tm = pd.read_csv(RESULTS_DIR / "timing/benchmark_designs.csv")
    tm_meas = tm[tm["mc_100000_status"] == "measured"].copy()
    tm_meas_rate = tm_meas["mc_100000_rejected"] / tm_meas["mc_100000_R"]
    tm_meas_mcse_pp = np.sqrt(tm_meas_rate * (1.0 - tm_meas_rate) / tm_meas["mc_100000_R"]) * 100.0
    tm_corr_diff_pp = np.abs(tm_meas["corrected_welch"] - tm_meas_rate) * 100.0
    tm_speedup = tm["mc_1000_wall_median_s"] / tm["evaluate_wall_median_s"]

    add("timing.n_designs", "Section 6 (Computing time)", int(len(tm)))
    add("timing.evaluate.wall_min_s", "Section 6 (Computing time)", float(tm["evaluate_wall_median_s"].min()))
    add("timing.evaluate.wall_max_s", "Section 6 (Computing time)", float(tm["evaluate_wall_median_s"].max()))
    add("timing.mc1000.wall_min_s", "Section 6 (Computing time)", float(tm["mc_1000_wall_median_s"].min()))
    add("timing.mc1000.wall_max_s", "Section 6 (Computing time)", float(tm["mc_1000_wall_median_s"].max()))
    add("timing.speedup_mc1000.min", "Section 6 (Computing time)", float(tm_speedup.min()))
    add("timing.speedup_mc1000.max", "Section 6 (Computing time)", float(tm_speedup.max()))
    add("timing.mc100000.measured_count", "Section 6 (Computing time)", int(len(tm_meas)))
    add("timing.mc100000.extrapolated_count", "Section 6 (Computing time)", int((tm["mc_100000_status"] == "extrapolated").sum()))
    add("timing.mc100000.wall_min_s", "Section 6 (Computing time)", float(tm_meas["mc_100000_wall_s"].min()))
    add("timing.mc100000.wall_max_s", "Section 6 (Computing time)", float(tm_meas["mc_100000_wall_s"].max()))
    add("timing.mc100000.corrected_med_abs_diff_pp", "Section 6 (Computing time)", float(np.median(tm_corr_diff_pp)))
    add("timing.mc100000.ref_mcse_med_pp", "Section 6 (Computing time)", float(np.median(tm_meas_mcse_pp)))

    rep32 = pd.read_csv(RESULTS_DIR / "timing/repeat_check.csv").set_index("run_label")
    rel_inc_32 = float(rep32.loc["batch_2_after", "mc_100000_wall_s"] / rep32.loc["batch_1_initial", "mc_100000_wall_s"] - 1.0)
    add("timing.repeat32.mc100000_rel_increase", "Section 6 (Computing time)", rel_inc_32)

    # --- 23. bfi multi-group WLSMV invariance tests ---
    inv_m = pd.read_csv(RESULTS_DIR / "bfi/wlsmv_invariance_models.csv")
    inv_l = pd.read_csv(RESULTS_DIR / "bfi/wlsmv_invariance_lrt.csv")
    inv_m0 = inv_m[inv_m["model"] == "M0"].set_index("scale")
    inv_m1_m0 = inv_l[(inv_l["from_model"] == "M0") & (inv_l["to_model"] == "M1")].set_index("scale")
    add("bfi.wlsmv.m1_vs_m0.p_min", "Section 5", float(inv_m1_m0["p_value"].min()))
    add("bfi.wlsmv.m1_vs_m0.p_max", "Section 5", float(inv_m1_m0["p_value"].max()))
    add("bfi.wlsmv.m0.rmsea_min", "Section 5", float(inv_m0["rmsea_robust"].min()))
    add("bfi.wlsmv.m0.rmsea_max", "Section 5", float(inv_m0["rmsea_robust"].max()))
    add("bfi.wlsmv.m0.A.rmsea", "Section 5", float(inv_m0.loc["A", "rmsea_robust"]))

    # --- 24. Agreeableness under other WLSMV measurement models ---
    agm = pd.read_csv(RESULTS_DIR / "bfi/agreeableness_models.csv").set_index("scenario")
    agfit = pd.read_csv(RESULTS_DIR / "bfi/agreeableness_model_fits.csv").set_index("model")
    for sc in ("Aw", "B", "Bpsi", "C", "D"):
        row_sc = agm.loc[sc]
        k_m = int(row_sc["mc_rejected"])
        n_m = int(row_sc["mc_R"])
        m_lo, m_hi = wilson99_scalar(k_m, n_m)
        add(f"bfi.A_models.{sc}.corrected", "Section 5 (Agreeableness under other measurement models)", float(row_sc["corrected"]))
        add(f"bfi.A_models.{sc}.mc_rate", "Section 5 (Agreeableness under other measurement models)", k_m / n_m)
        add(f"bfi.A_models.{sc}.mc_lo", "Section 5 (Agreeableness under other measurement models)", m_lo)
        add(f"bfi.A_models.{sc}.mc_hi", "Section 5 (Agreeableness under other measurement models)", m_hi)
    b_only = int(agm.loc["B", "paired_B_only"])
    c_only = int(agm.loc["B", "paired_C_only"])
    n_pair = int(agm.loc["B", "mc_R"])
    p_diff = (c_only - b_only) / n_pair
    # Sample variance of paired indicator difference d_i in {-1, 0, +1}
    d_mean = (b_only - c_only) / n_pair
    d_var = ((b_only + c_only) - n_pair * d_mean * d_mean) / (n_pair - 1)
    p_se = math.sqrt(d_var / n_pair)
    add("bfi.A_models.BC.paired_mc_diff_pp", "Section 5 (Agreeableness under other measurement models)", p_diff * 100.0)
    add("bfi.A_models.BC.paired_mc_se_pp", "Section 5 (Agreeableness under other measurement models)", p_se * 100.0)
    add("bfi.A_models.B.rmsea_robust", "Section 5 (Agreeableness under other measurement models)", float(agfit.loc["B", "rmsea_robust"]))
    add("bfi.A_models.M0.rmsea_robust", "Section 5 (Agreeableness under other measurement models)", float(agfit.loc["M0", "rmsea_robust"]))
    add("bfi.A_models.min_corrected", "Section 5 (Agreeableness under other measurement models)", float(agm["corrected"].min()))
    add("bfi.A_models.max_corrected", "Section 5 (Agreeableness under other measurement models)", float(agm["corrected"].max()))

    # --- 25. Accuracy with lavaan WLSMV estimates (8 conditions x 500 datasets) ---
    wpc = pd.read_csv(RESULTS_DIR / "bfi/wlsmv_plugin_conditions.csv")
    wpd = pd.read_csv(RESULTS_DIR / "bfi/wlsmv_plugin_datasets.csv")
    add("wlsmv_plugin.total_fits", "Section 5 (Accuracy with lavaan WLSMV estimates)", int(len(wpd)))
    add("wlsmv_plugin.usable_fits", "Section 5 (Accuracy with lavaan WLSMV estimates)", int(((wpd["category"] == "usable") & (wpd["interval_status"] == "Available")).sum()))
    wp_stats = {}
    for _, crow in wpc.iterrows():
        cid = int(crow["condition"])
        t_app = float(crow["truth_approximation"])
        sub = wpd[wpd["condition"] == cid]
        err = sub["corrected"] - t_app
        cov_i = float(((sub["interval_lower"] <= t_app) & (t_app <= sub["interval_upper"])).mean())
        miss_above = int((sub["interval_upper"] < t_app).sum())
        miss_below = int((sub["interval_lower"] > t_app).sum())
        wp_stats[cid] = {
            "bias_i": float(err.mean()),
            "rmse_i": float(np.sqrt(np.mean(err ** 2))),
            "mean_width": float((sub["interval_upper"] - sub["interval_lower"]).mean()),
            "cov_i": cov_i,
            "miss_above": miss_above,
            "miss_total": miss_above + miss_below,
        }
    eq_cids = [0, 1, 2, 3, 4, 5]
    add("wlsmv_plugin.equal.min_bias_i", "Section 5 (Accuracy with lavaan WLSMV estimates)", min(wp_stats[c]["bias_i"] for c in eq_cids))
    add("wlsmv_plugin.equal.max_bias_i", "Section 5 (Accuracy with lavaan WLSMV estimates)", max(wp_stats[c]["bias_i"] for c in eq_cids))
    add("wlsmv_plugin.equal.min_cov_i", "Section 5 (Accuracy with lavaan WLSMV estimates)", min(wp_stats[c]["cov_i"] for c in eq_cids))
    add("wlsmv_plugin.equal.max_cov_i", "Section 5 (Accuracy with lavaan WLSMV estimates)", max(wp_stats[c]["cov_i"] for c in eq_cids))
    add("wlsmv_plugin.cond0.cov_i", "Section 5 (Accuracy with lavaan WLSMV estimates)", wp_stats[0]["cov_i"])
    add("wlsmv_plugin.cond1.cov_i", "Section 5 (Accuracy with lavaan WLSMV estimates)", wp_stats[1]["cov_i"])
    max_cov_drop_pp = max((cov_counts[c][0] / cov_counts[c][2] - wp_stats[c]["cov_i"]) * 100.0 for c in eq_cids)
    add("wlsmv_plugin.equal.max_cov_drop_vs_ml_pp", "Section 5 (Accuracy with lavaan WLSMV estimates)", max_cov_drop_pp)
    add("wlsmv_plugin.cond6.bias_i", "Section 5 (Accuracy with lavaan WLSMV estimates)", wp_stats[6]["bias_i"])
    add("wlsmv_plugin.cond7.bias_i", "Section 5 (Accuracy with lavaan WLSMV estimates)", wp_stats[7]["bias_i"])
    add("wlsmv_plugin.cond6.cov_i", "Section 5 (Accuracy with lavaan WLSMV estimates)", wp_stats[6]["cov_i"])
    add("wlsmv_plugin.cond6.rmse_i", "Section 5 (Accuracy with lavaan WLSMV estimates)", wp_stats[6]["rmse_i"])
    add("wlsmv_plugin.cond6.mean_width", "Section 5 (Accuracy with lavaan WLSMV estimates)", wp_stats[6]["mean_width"])
    add("wlsmv_plugin.cond7.cov_i", "Section 5 (Accuracy with lavaan WLSMV estimates)", wp_stats[7]["cov_i"])
    add("wlsmv_plugin.cond1.misses_above_i", "Section 5 (Accuracy with lavaan WLSMV estimates)", wp_stats[1]["miss_above"])
    add("wlsmv_plugin.cond1.misses_total_i", "Section 5 (Accuracy with lavaan WLSMV estimates)", wp_stats[1]["miss_total"])
    add("wlsmv_plugin.cond7.misses_above_i", "Section 5 (Accuracy with lavaan WLSMV estimates)", wp_stats[7]["miss_above"])
    add("wlsmv_plugin.cond7.misses_total_i", "Section 5 (Accuracy with lavaan WLSMV estimates)", wp_stats[7]["miss_total"])

    # --- 26. Second-order and parameter-sampling intervals (14 conditions x 500 datasets; Table S1) ---
    icc = pd.read_csv(RESULTS_DIR / "bfi/interval_comparison_conditions.csv")
    icr = pd.read_csv(RESULTS_DIR / "bfi/interval_comparison_replications.csv")
    add("intervals.total_datasets", "Section 5 / Online Resource 1 (Section S2)", int(len(icr)))
    all_avail = ((icr["d1_status"] == "available") & (icr["d2_status"] == "available") & (icr["ps_status"] == "available")).sum()
    add("intervals.all_available_count", "Online Resource 1 (Section S2)", int(all_avail))

    ic_stats: dict[tuple[int, str], dict[str, float]] = {}
    d1_cpu_means, d2_ps_cpu_means = [], []
    near05_ks = [2, 3, 4, 5, 10, 11, 12, 13]
    near05_dist_pp = []
    near05_mcse_pp = []
    d1_mcse_shifts_pp = []
    ps_switch_count = 0
    ps_switch_hi_pcts = []

    for _, crow in icc.iterrows():
        k_id = int(crow["condition"])
        t_app = float(crow["truth_approximation"])
        t_mc = int(crow["truth_mc_rejections"]) / int(crow["truth_mc_trials"])
        mcse_ii = math.sqrt(t_mc * (1.0 - t_mc) / int(crow["truth_mc_trials"]))
        add(f"intervals.k{k_id}.truth_approx", f"Table S1 (k={k_id})", t_app)
        sub = icr[icr["condition"] == k_id]
        for m_name in ("d1", "d2", "ps"):
            lo = sub[f"{m_name}_lo"].to_numpy(dtype=float)
            hi = sub[f"{m_name}_hi"].to_numpy(dtype=float)
            cov_i = float(np.mean((lo <= t_app) & (t_app <= hi)))
            cov_ii = float(np.mean((lo <= t_mc) & (t_mc <= hi)))
            miss_above = float(np.mean(hi < t_app))
            miss_below = float(np.mean(lo > t_app))
            width_pp = float(np.mean(hi - lo) * 100.0)
            cpu_mean = float(sub[f"{m_name}_cpu_s"].mean())
            ic_stats[(k_id, m_name)] = {
                "cov_i": cov_i, "cov_ii": cov_ii,
                "miss_above": miss_above, "miss_below": miss_below,
                "width_pp": width_pp, "cpu_mean": cpu_mean,
            }
            add(f"intervals.k{k_id}.{m_name}.cov_i", f"Table S1 (k={k_id}, {m_name.upper()})", cov_i)
            add(f"intervals.k{k_id}.{m_name}.width_pp", f"Table S1 (k={k_id}, {m_name.upper()})", width_pp)
            add(f"intervals.k{k_id}.{m_name}.miss_above_i", f"Table S1 (k={k_id}, {m_name.upper()})", miss_above)
            add(f"intervals.k{k_id}.{m_name}.miss_below_i", f"Table S1 (k={k_id}, {m_name.upper()})", miss_below)
            add(f"intervals.k{k_id}.{m_name}.cov_ii", f"Table S1 (k={k_id}, {m_name.upper()})", cov_ii)
            if m_name == "d1":
                d1_cpu_means.append(cpu_mean)
            else:
                d2_ps_cpu_means.append(cpu_mean)
        if k_id in near05_ks:
            near05_dist_pp.append(max(abs(t_app - 0.05), abs(t_mc - 0.05)) * 100.0)
            near05_mcse_pp.append(mcse_ii * 100.0)
            for m_name in ("d1", "ps"):
                lo = sub[f"{m_name}_lo"].to_numpy(dtype=float)
                hi = sub[f"{m_name}_hi"].to_numpy(dtype=float)
                c_mid = float(np.mean((lo <= t_mc) & (t_mc <= hi)))
                c_lo = float(np.mean((lo <= t_mc - 2.0 * mcse_ii) & (t_mc - 2.0 * mcse_ii <= hi)))
                c_hi = float(np.mean((lo <= t_mc + 2.0 * mcse_ii) & (t_mc + 2.0 * mcse_ii <= hi)))
                if m_name == "d1":
                    d1_mcse_shifts_pp.append(max(abs(c_lo - c_mid), abs(c_hi - c_mid)) * 100.0)
                else:
                    if min(c_lo, c_mid, c_hi) == 0.0 and max(c_lo, c_mid, c_hi) > 0.96:
                        ps_switch_count += 1
                        ps_switch_hi_pcts.append(max(c_lo, c_mid, c_hi) * 100.0)

    small_above05 = [1, 7, 9]
    near05_obs = [2, 4, 10, 12]
    near05_300 = [3, 5, 11, 13]
    remaining_obs = [0, 6, 8]
    add("intervals.small_above05.d1.cov_i_min", "Section 5 (Second-order and parameter-sampling intervals)", min(ic_stats[(k, "d1")]["cov_i"] for k in small_above05))
    add("intervals.small_above05.d1.cov_i_max", "Section 5 (Second-order and parameter-sampling intervals)", max(ic_stats[(k, "d1")]["cov_i"] for k in small_above05))
    add("intervals.small_above05.ps.cov_i_min", "Section 5 / Section 7.4", min(ic_stats[(k, "ps")]["cov_i"] for k in small_above05))
    add("intervals.small_above05.ps.cov_i_max", "Section 5 / Section 7.4", max(ic_stats[(k, "ps")]["cov_i"] for k in small_above05))
    add("intervals.near05.d1_d2.cov_i_min", "Section 5 (Second-order and parameter-sampling intervals)", min(ic_stats[(k, m)]["cov_i"] for k in near05_ks for m in ("d1", "d2")))
    add("intervals.near05.d1_d2.cov_i_max", "Section 5 (Second-order and parameter-sampling intervals)", max(ic_stats[(k, m)]["cov_i"] for k in near05_ks for m in ("d1", "d2")))
    add("intervals.near05_obs.ps.cov_i_min", "Section 5 (Second-order and parameter-sampling intervals)", min(ic_stats[(k, "ps")]["cov_i"] for k in near05_obs))
    add("intervals.near05_obs.ps.cov_i_max", "Section 5 (Second-order and parameter-sampling intervals)", max(ic_stats[(k, "ps")]["cov_i"] for k in near05_obs))
    add("intervals.near05_300.ps.cov_i_min", "Section 5 (Second-order and parameter-sampling intervals)", min(ic_stats[(k, "ps")]["cov_i"] for k in near05_300))
    add("intervals.near05_300.ps.cov_i_max", "Section 5 (Second-order and parameter-sampling intervals)", max(ic_stats[(k, "ps")]["cov_i"] for k in near05_300))
    add("intervals.null_obs.ps.miss_pct_min", "Section 7.4", min((1.0 - ic_stats[(k, "ps")]["cov_i"]) * 100.0 for k in (4, 12)))
    add("intervals.null_obs.ps.miss_pct_max", "Section 7.4", max((1.0 - ic_stats[(k, "ps")]["cov_i"]) * 100.0 for k in (4, 12)))
    add("intervals.remaining_obs.cov_i_min", "Section 5 (Second-order and parameter-sampling intervals)", min(ic_stats[(k, m)]["cov_i"] for k in remaining_obs for m in ("d1", "d2", "ps")))
    add("intervals.remaining_obs.cov_i_max", "Section 5 (Second-order and parameter-sampling intervals)", max(ic_stats[(k, m)]["cov_i"] for k in remaining_obs for m in ("d1", "d2", "ps")))
    add("intervals.cpu.d1_max_s", "Section 5 (Second-order and parameter-sampling intervals)", max(d1_cpu_means))
    add("intervals.cpu.d2_ps_min_s", "Section 5 (Second-order and parameter-sampling intervals)", min(d2_ps_cpu_means))
    add("intervals.cpu.d2_ps_max_s", "Section 5 (Second-order and parameter-sampling intervals)", max(d2_ps_cpu_means))
    add("intervals.near05.truth_dist_max_pp", "Online Resource 1 (Table S1 Note)", max(near05_dist_pp))
    add("intervals.near05.truth_mcse_pp", "Online Resource 1 (Table S1 Note)", float(np.mean(near05_mcse_pp)))
    add("intervals.near05.truth_2mcse_pp", "Section 5 (Second-order and parameter-sampling intervals)", 2.0 * float(np.mean(near05_mcse_pp)))
    add("intervals.near05.d1_mcse_shift_max_pp", "Section 5 / Table S1 Note", max(d1_mcse_shifts_pp))
    add("intervals.near05.ps_switch_count", "Section 5 / Table S1 Note", int(ps_switch_count))
    add("intervals.near05.ps_switch_hi_min_pct", "Section 5 / Table S1 Note", min(ps_switch_hi_pcts))

    # --- 27. Stress test: 228 difficult conditions and 160 independent conditions ---
    st_diff = pd.read_csv(RESULTS_DIR / "stress_test/difficult_conditions.csv")
    st_ex = st_diff[st_diff["subset"] == "exact_short"]
    st_mc = st_diff[st_diff["subset"] == "mc_multi"]
    ex_err_pp = np.abs(st_ex["corrected_welch"] - st_ex["exact_welch"]) * 100.0
    mc_err_pp = np.abs(st_mc["corrected_welch"] - (st_mc["mc_welch_rejected"] / st_mc["mc_R"])) * 100.0
    st_ref = np.where(st_diff["subset"] == "exact_short", st_diff["exact_welch"], st_diff["mc_welch_rejected"] / st_diff["mc_R"])
    st_fail = (np.abs(st_diff["corrected_welch"] - st_ref) * 100.0) > 2.0
    st_flag = (st_diff["E_min"] < 2.0) | (st_diff["clipped"] == True)

    add("stress.difficult.count", "Section 7.4", int(len(st_diff)))
    add("stress.difficult.exact.max_err_pp", "Section 7.4", float(ex_err_pp.max()))
    add("stress.difficult.mc.max_err_pp", "Section 7.4", float(mc_err_pp.max()))
    add("stress.difficult.fail_gt2pp_count", "Section 7.4", int(st_fail.sum()))
    add("stress.difficult.diag_flagged_fail_count", "Section 7.4", int((st_fail & st_flag).sum()))

    st_ind = pd.read_csv(RESULTS_DIR / "stress_test/independent_conditions.csv")
    ind_err_pp = np.abs(st_ind["corrected_welch"] - (st_ind["mc_welch_rejected"] / st_ind["mc_R"])) * 100.0
    ind_fail = ind_err_pp > 2.0
    ind_flag = (st_ind["E_min"] < 2.0) | (st_ind["clipped"] == True)
    add("stress.independent.count", "Section 7.4", int(len(st_ind)))
    add("stress.independent.fail_gt2pp_count", "Section 7.4", int(ind_fail.sum()))
    add("stress.independent.diag_flagged_fail_count", "Section 7.4", int((ind_fail & ind_flag).sum()))
    add("stress.independent.diag_flagged_count", "Section 7.4", int(ind_flag.sum()))
    add("stress.independent.diag_flagged_rate", "Section 7.4", float(ind_flag.mean()))

    fig_data = {
        "Figure_1": fig1_rows,
        "Figure_3": fig3_rows,
        "Figure_4": fig4_rows,
        "Figure_5": fig5_rows,
        "Figure_C1": figc1_rows,
    }
    return records, fig_data


def plot_figures(fig_data: dict[str, list[dict]]) -> None:
    FIG_DIR.mkdir(parents=True, exist_ok=True)
    plt.rcParams.update({
        "font.family": "DejaVu Serif",
        "mathtext.fontset": "dejavuserif",
        "font.size": 9.5,
        "axes.spines.top": False,
        "axes.spines.right": False,
        "pdf.fonttype": 42,
    })
    plt.rcParams["mathtext.default"] = "regular"

    # Figure 1
    f1 = fig_data["Figure_1"]
    taus = [0.5, 1.0, 1.5]
    sd_r, sd_f = math.sqrt(2.0), math.sqrt(3.0)
    xs = np.linspace(-5.0, 6.0, 600)
    fig, axes = plt.subplots(1, 2, figsize=(8.8, 3.8), layout="constrained")
    axes[0].plot(xs, norm.pdf(xs, 0.0, sd_r), color="0.15", lw=1.6, label=r"Reference ($\theta_r=1$)")
    axes[0].plot(xs, norm.pdf(xs, 0.0, sd_f), "--", color="0.45", lw=1.6, label=r"Focal ($\theta_f=2$)")
    for tv in taus:
        axes[0].axvline(tv, color="0.65", ls=":", lw=1.0)
    axes[0].set(title="(a) Latent response densities", xlabel=r"Latent response $y^*$", ylabel="Density")
    axes[0].legend(frameon=False, fontsize=8.5)

    cats = np.arange(4)
    w = 0.36
    pr = [r["reference"] for r in f1[:4]]
    pf = [r["focal"] for r in f1[:4]]
    axes[1].bar(cats - w / 2, pr, width=w, color="0.25", label="Reference")
    axes[1].bar(cats + w / 2, pf, width=w, color="0.72", edgecolor="0.2", label="Focal")
    axes[1].set(title="(b) Category probabilities", xlabel="Category", ylabel="Probability", xticks=cats)
    axes[1].legend(frameon=False, fontsize=8.5)
    fig.savefig(FIG_DIR / "Figure_1.pdf")
    plt.close(fig)

    # Figure 4
    f4 = fig_data["Figure_4"]
    fig, axes = plt.subplots(1, 2, figsize=(9.2, 4.2), sharex=True, sharey=True, layout="constrained")
    maximum = max(max(r["original"], r["corrected"], r["hi99"]) for r in f4) * 1.04
    for ax, key, title in zip(axes, ("original", "corrected"), ("(a) Original approximation", "(b) Corrected approximation")):
        ax.plot([0, maximum], [0, maximum], "--", color=".55", lw=0.8, label="$y=x$")
        for small in (False, True):
            for inside in (True, False):
                sub = [r for r in f4 if r["small_unbalanced"] == small and r["inside_" + key] == inside]
                if not sub:
                    continue
                xv = [r[key] for r in sub]
                yv = [r["mc_rate"] for r in sub]
                ax.errorbar(
                    xv, yv,
                    yerr=[[r["mc_rate"] - r["lo99"] for r in sub], [r["hi99"] - r["mc_rate"] for r in sub]],
                    fmt="none", ecolor=".7", elinewidth=0.65, alpha=0.75, zorder=1,
                )
                lbl = ("$n_r=30$, ratio=.5" if small else "Other conditions") + ("; inside" if inside else "; outside")
                ax.scatter(
                    xv, yv, marker="s" if small else "o", s=22 if inside else 38,
                    facecolors="none" if inside else "black", edgecolors="black", linewidths=0.75, label=lbl, zorder=2,
                )
        ax.set(title=title, xlabel="Approximate rejection probability", xlim=(0, maximum), ylim=(0, maximum))
        ax.set_aspect("equal", adjustable="box")
        ax.grid(alpha=0.15)
    axes[0].set_ylabel("MC rejection probability (99% Wilson CI)")
    axes[1].legend(loc="lower right", fontsize=6.5, framealpha=0.95)
    fig.savefig(FIG_DIR / "Figure_4.pdf")
    plt.close(fig)

    # Figure 3
    f3 = fig_data["Figure_3"]
    fig, ax = plt.subplots(figsize=(7.6, 4.8), layout="constrained")
    for e_v, color in ((0.1, "0.05"), (0.2, "0.5")):
        for ratio_v, ls, mk in ((1, "-", "o"), (0.5, "--", "s")):
            sub = sorted((r for r in f3 if abs(r["e_probability"] - e_v) < 1e-12 and abs(r["nf_over_nr"] - ratio_v) < 1e-12), key=lambda r: r["nr"])
            ax.plot([r["nr"] for r in sub], [r["D_tol"] for r in sub], ls, marker=mk, ms=4, color=color, label=rf"$e={e_v:.2f},\ n_f/n_r={ratio_v:g}$")
    for y in (0.20, 0.40):
        ax.axhline(y, color=".7", ls=":", lw=1.0)
    ax.set_xscale("log")
    ax.set(xlabel=r"$n_r$ (respondents; logarithmic scale)", ylabel=r"$D_{\mathrm{tol}}$ (signed scale-level $D_s$ magnitude)", ylim=(0, 0.43))
    ax.legend(frameon=False)
    fig.savefig(FIG_DIR / "Figure_3.pdf")
    plt.close(fig)

    # Figure 5
    f5 = fig_data["Figure_5"]
    fig, ax = plt.subplots(figsize=(7.0, 4.2), layout="constrained")
    for i, r in enumerate(f5):
        p_c = r["corrected"]
        ax.errorbar(p_c, i + 0.12, xerr=[[p_c - r["delta_lo95"]], [r["delta_hi95"] - p_c]], fmt="o", color="black", capsize=3, label="Corrected approximation; delta 95% CI" if i == 0 else None)
        p_m = r["mc_rate"]
        ax.errorbar(p_m, i - 0.12, xerr=[[p_m - r["mc_lo99"]], [r["mc_hi99"] - p_m]], fmt="s", markerfacecolor="white", color=".4", capsize=3, label="MC rate; Wilson 99% CI" if i == 0 else None)
    for x, ls in ((0.05, ":"), (0.10, "--")):
        ax.axvline(x, color=".55", ls=ls, lw=1.0, label=f"Reference {x:.2f}")
    ax.set(yticks=list(range(5)), yticklabels=["Agreeableness (A)", "Conscientiousness (C)", "Extraversion (E)", "Neuroticism (N)", "Openness (O)"], xlabel="Rejection probability", ylim=(-0.65, 4.65))
    ax.invert_yaxis()
    ax.legend(loc="upper right", fontsize=7.0)
    ax.grid(axis="x", alpha=0.18)
    fig.savefig(FIG_DIR / "Figure_5.pdf")
    plt.close(fig)

    # Figure C1
    fc1 = fig_data["Figure_C1"]
    fig, ax = plt.subplots(figsize=(7.6, 4.8), layout="constrained")
    for ratio_v, ls, color in zip((0.5, 0.8, 1.25, 2.0), ("-", "--", "-.", ":"), ("0.05", "0.35", "0.55", "0.15")):
        sub = [r for r in fc1 if abs(r["theta_f_over_theta_r"] - ratio_v) < 1e-12]
        ax.plot([r["tau"] for r in sub], [r["Delta_probability"] for r in sub], ls, color=color, lw=1.8, label=rf"$\theta_f/\theta_r={ratio_v:g}$")
        star = sub[0]["tau_star_positive"]
        sr, sf = math.sqrt(2.0), math.sqrt(1.0 + ratio_v)
        val = float(ndtr(star / sr) - ndtr(star / sf))
        ax.scatter([-star, star], [-val, val], marker="o", facecolors="white", edgecolors=color, s=32, zorder=4)
    ax.axhline(0, color=".65", lw=0.6)
    ax.axvline(0, color=".65", lw=0.6)
    ax.set(xlabel=r"Threshold $\tau$ (latent-response units)", ylabel=r"$\Delta(\tau)$ (expected category-score difference)", xlim=(-4, 4))
    ax.legend(loc="lower center", bbox_to_anchor=(0.5, 1.01), frameon=False, ncol=4, fontsize=9)
    fig.savefig(FIG_DIR / "Figure_C1.pdf")
    plt.close(fig)


def merge_manuscript_map(records: list[dict]) -> list[dict]:
    map_path = Path(__file__).resolve().parent / "manuscript_map.csv"
    primary_map: dict[str, tuple[str, str]] = {}
    if map_path.is_file():
        with map_path.open("r", encoding="utf-8", newline="") as fh:
            for row in csv.DictReader(fh):
                rid = row["id"].strip()
                if rid and rid not in primary_map:
                    primary_map[rid] = (row["manuscript_text"], row["rounding_rule"])
    merged = []
    for rec in records:
        mt, rr = primary_map.get(rec["id"], ("", ""))
        merged.append({
            "id": rec["id"],
            "location": rec["location"],
            "value": rec["value"],
            "manuscript_text": mt,
            "rounding_rule": rr,
        })
    return merged


def main() -> int:
    OUTPUT_DIR.mkdir(parents=True, exist_ok=True)
    FIG_DIR.mkdir(parents=True, exist_ok=True)
    records, fig_data = compute_all_numbers()
    merged_records = merge_manuscript_map(records)
    write_dict_csv(
        OUTPUT_DIR / "numbers.csv",
        ["id", "location", "value", "manuscript_text", "rounding_rule"],
        merged_records,
    )
    for name, rows in fig_data.items():
        write_dict_csv(FIG_DIR / f"{name}_data.csv", list(rows[0].keys()), rows)
    plot_figures(fig_data)
    print(f"recomputed_numbers={len(merged_records)} figures={len(fig_data)}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())

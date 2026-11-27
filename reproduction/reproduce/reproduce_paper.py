"""Recompute all manuscript numerical results and figure data/PDFs from results/ and data/."""
from __future__ import annotations

import csv
import math
import re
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


def main() -> int:
    OUTPUT_DIR.mkdir(parents=True, exist_ok=True)
    FIG_DIR.mkdir(parents=True, exist_ok=True)
    records, fig_data = compute_all_numbers()
    write_dict_csv(OUTPUT_DIR / "numbers.csv", ["id", "location", "value"], records)
    for name, rows in fig_data.items():
        write_dict_csv(FIG_DIR / f"{name}_data.csv", list(rows[0].keys()), rows)
    plot_figures(fig_data)
    print(f"recomputed_numbers={len(records)} figures={len(fig_data)}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())

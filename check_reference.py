"""Cross-platform reference calculation and comparison script (Python)."""
from __future__ import annotations

import argparse
import json
import math
import platform
import sys
import tempfile
from pathlib import Path

import numpy as np
import pandas as pd
import scipy

FORMULA_KEYS = ("D_s", "D_u", "K", "original", "corrected", "D_tol")
DIAGNOSTIC_KEYS = ("min_category_prob", "var_r", "var_f", "skew_r", "skew_f")
POOLED_KEYS = ("original", "rescaled", "edgeworth", "h", "df_effective")
EXTRA_KEYS = ("baseline", "delta_risk", *(f"diagnostics.{k}" for k in DIAGNOSTIC_KEYS),
              *(f"pooled.{k}" for k in POOLED_KEYS))
PROB_KEYS = ("K", "original", "corrected", "baseline", "pooled.original",
             "pooled.rescaled", "pooled.edgeworth", "diagnostics.min_category_prob")
ABS_TOL = 1e-9
REL_TOL = 1e-9
REL_THRESHOLD = 1e-6


def _is_finite_number(val) -> bool:
    if isinstance(val, bool) or not isinstance(val, (int, float)):
        return False
    return math.isfinite(float(val))


def _sanitize_json(obj):
    if isinstance(obj, dict):
        return {str(k): _sanitize_json(v) for k, v in obj.items()}
    if isinstance(obj, (list, tuple)):
        return [_sanitize_json(v) for v in obj]
    if isinstance(obj, (np.integer,)):
        return int(obj)
    if isinstance(obj, (np.floating, float)):
        v = float(obj)
        if math.isnan(v):
            return "NaN"
        if math.isinf(v):
            return "Inf" if v > 0 else "-Inf"
        return v
    if isinstance(obj, np.ndarray):
        return _sanitize_json(obj.tolist())
    return obj


def _flatten_numeric(obj, prefix: str = "") -> dict[str, float]:
    out: dict[str, float] = {}
    if isinstance(obj, dict):
        for k, v in obj.items():
            sub = f"{prefix}.{k}" if prefix else str(k)
            out.update(_flatten_numeric(v, sub))
    elif isinstance(obj, (list, tuple)):
        for i, v in enumerate(obj):
            sub = f"{prefix}[{i}]"
            out.update(_flatten_numeric(v, sub))
    elif not isinstance(obj, bool) and isinstance(obj, (int, float)):
        out[prefix] = float(obj)
    return out


def compute_current(inputs_path: Path, fit_csv_path: Path, work_dir: Path | None = None) -> dict:
    from ordinvrisk import evaluate, fit_m1, pooled_risk, risk_interval_delta

    inputs = json.loads(inputs_path.read_text(encoding="utf-8"))
    formula_results: dict[str, dict] = {}
    for case in inputs["cases"]:
        cid = case["id"]
        expanded = case.get("check_pooled", False)
        keys = FORMULA_KEYS + EXTRA_KEYS if expanded else FORMULA_KEYS
        try:
            res = evaluate(case["params"], case["n_r"], case["n_f"])
            row = {k: "not_applicable" if expanded and k == "D_u" and res[k] is None else float(res[k])
                   for k in FORMULA_KEYS}
            if expanded:
                pooled = pooled_risk(case["params"], case["n_r"], case["n_f"])
                row.update(baseline=float(res["baseline"]), delta_risk=float(res["delta_risk"]))
                row.update({f"diagnostics.{k}": float(res["diagnostics"][k]) for k in DIAGNOSTIC_KEYS})
                row.update({f"pooled.{k}": float(pooled[k]) for k in POOLED_KEYS})
            formula_results[cid] = row
        except Exception as exc:
            formula_results[cid] = {
                "error": f"{type(exc).__name__}: {exc}",
                **{k: "numerical_failure" for k in keys},
            }

    df = pd.read_csv(fit_csv_path)
    items = ["A1", "A2", "A3", "A4", "A5"]
    fit_runs = []
    for run_idx in range(2):
        tmp_dir = (work_dir / f"fit_run_{run_idx}") if work_dir else Path(tempfile.mkdtemp(prefix=f"fit_run_{run_idx}_"))
        tmp_dir.mkdir(parents=True, exist_ok=True)
        fit = fit_m1(df, items, "group", reference=1, categories=6, workers=1, work_dir=tmp_dir)
        delta = risk_interval_delta(fit)
        run_record = {
            "run": run_idx + 1,
            "status": fit.get("status", "unknown"),
            "risk": fit.get("risk", "not_applicable"),
            "params": fit.get("params", "not_applicable"),
            "delta": delta,
        }
        fit_runs.append(run_record)

    # Check local repeatability between run 1 and run 2
    r1_nums = _flatten_numeric({"risk": fit_runs[0]["risk"], "params": fit_runs[0]["params"], "delta": fit_runs[0]["delta"]})
    r2_nums = _flatten_numeric({"risk": fit_runs[1]["risk"], "params": fit_runs[1]["params"], "delta": fit_runs[1]["delta"]})
    common_keys = sorted(set(r1_nums) & set(r2_nums))
    if common_keys and fit_runs[0]["status"] == fit_runs[1]["status"]:
        diffs = [abs(r1_nums[k] - r2_nums[k]) for k in common_keys if math.isfinite(r1_nums[k]) and math.isfinite(r2_nums[k])]
        repeat_max_abs = max(diffs) if diffs else 0.0
        local_repeatable = repeat_max_abs <= 1e-12
    else:
        repeat_max_abs = None
        local_repeatable = False

    return _sanitize_json({
        "language": "python",
        "environment": {
            "platform": platform.platform(),
            "system": platform.system(),
            "machine": platform.machine(),
            "python_version": sys.version,
            "numpy_version": np.__version__,
            "scipy_version": scipy.__version__,
            "pandas_version": pd.__version__,
        },
        "formula": formula_results,
        "fit": {
            "runs": fit_runs,
            "local_repeat_max_abs_diff": repeat_max_abs,
            "local_repeatable": local_repeatable,
        },
    })


def compare_formula_value(key: str, cur_val, ref_val) -> dict:
    if cur_val == "not_applicable" or ref_val == "not_applicable":
        return {"status": "not_compared", "current": cur_val, "reference": ref_val, "abs_diff": None, "rel_diff": None, "ref_below_1e6": False}
    if not _is_finite_number(cur_val) or not _is_finite_number(ref_val):
        return {"status": "numerical_failure", "current": cur_val, "reference": ref_val, "abs_diff": None, "rel_diff": None, "ref_below_1e6": False}
    cur_f = float(cur_val)
    ref_f = float(ref_val)
    if key in PROB_KEYS and (cur_f < 0.0 or cur_f > 1.0 or ref_f < 0.0 or ref_f > 1.0):
        return {"status": "numerical_failure", "current": cur_f, "reference": ref_f, "abs_diff": abs(cur_f - ref_f), "rel_diff": None, "ref_below_1e6": abs(ref_f) < REL_THRESHOLD}
    abs_diff = abs(cur_f - ref_f)
    rel_diff = (abs_diff / abs(ref_f)) if abs(ref_f) > 0.0 else (0.0 if abs_diff == 0.0 else None)
    ref_below = abs(ref_f) < REL_THRESHOLD
    ok = (abs_diff <= ABS_TOL) or (abs(ref_f) >= REL_THRESHOLD and rel_diff is not None and rel_diff <= REL_TOL)
    return {
        "status": "consistent" if ok else "inconsistent",
        "current": cur_f,
        "reference": ref_f,
        "abs_diff": abs_diff,
        "rel_diff": rel_diff,
        "ref_below_1e6": ref_below,
    }


def _compare_numeric_dicts(cur_obj, ref_obj) -> dict:
    c_map = _flatten_numeric(cur_obj)
    r_map = _flatten_numeric(ref_obj)
    keys = sorted(set(c_map) & set(r_map))
    max_abs = 0.0
    max_rel = 0.0
    for k in keys:
        cv, rv = c_map[k], r_map[k]
        if math.isfinite(cv) and math.isfinite(rv):
            ad = abs(cv - rv)
            if ad > max_abs:
                max_abs = ad
            if abs(rv) > 0.0:
                rd = ad / abs(rv)
                if rd > max_rel:
                    max_rel = rd
    return {"compared_count": len(keys), "max_abs_diff": max_abs, "max_rel_diff": max_rel}


def compare_results(current: dict, reference: dict) -> tuple[dict, int]:
    if "formula" not in reference or not isinstance(reference["formula"], dict):
        return {"error": "Reference missing 'formula' section."}, 2
    if "formula" not in current or not isinstance(current["formula"], dict):
        return {"error": "Current results missing 'formula' section."}, 2

    cur_formula = current["formula"]
    ref_formula = reference["formula"]

    formula_report: dict[str, dict] = {}
    counts = {"consistent": 0, "inconsistent": 0, "numerical_failure": 0, "not_compared": 0, "ref_below_1e6": 0}
    max_abs_diff = 0.0
    max_rel_diff = 0.0

    for cid, cur_case in cur_formula.items():
        if cid not in ref_formula:
            return {"error": f"Reference missing formula case '{cid}'."}, 2
        ref_case = ref_formula[cid]
        if not isinstance(ref_case, dict):
            return {"error": f"Reference formula case '{cid}' is not an object."}, 2
        case_out = {}
        expanded = any(k in obj for k in EXTRA_KEYS for obj in (cur_case, ref_case))
        keys = FORMULA_KEYS + EXTRA_KEYS if expanded else FORMULA_KEYS
        for k in keys:
            if k not in ref_case:
                return {"error": f"Reference missing key '{k}' in case '{cid}'."}, 2
            if k not in cur_case:
                return {"error": f"Current results missing key '{k}' in case '{cid}'."}, 2
            entry = compare_formula_value(k, cur_case[k], ref_case[k])
            if expanded and entry["status"] == "not_compared" and cur_case[k] != ref_case[k]:
                entry["status"] = "inconsistent"
            case_out[k] = entry
            st = entry["status"]
            if st == "consistent":
                counts["consistent"] += 1
            elif st == "not_compared":
                counts["not_compared"] += 1
            elif st == "numerical_failure":
                counts["numerical_failure"] += 1
                counts["inconsistent"] += 1
            else:
                counts["inconsistent"] += 1
            if entry["ref_below_1e6"]:
                counts["ref_below_1e6"] += 1
            if entry["abs_diff"] is not None and entry["abs_diff"] > max_abs_diff:
                max_abs_diff = entry["abs_diff"]
            if entry["rel_diff"] is not None and entry["rel_diff"] > max_rel_diff:
                max_rel_diff = entry["rel_diff"]
        formula_report[cid] = case_out

    # Fit class comparison (does not affect exit code)
    fit_report: dict = {"status": "not_compared", "fit_status_differs": False}
    cur_fit = current.get("fit")
    ref_fit = reference.get("fit")
    if isinstance(cur_fit, dict) and isinstance(ref_fit, dict):
        cur_runs = cur_fit.get("runs", [])
        ref_runs = ref_fit.get("runs", [])
        if cur_runs and ref_runs:
            ref_repeatable = bool(ref_fit.get("local_repeatable", True))
            cur_statuses = [r.get("status") for r in cur_runs]
            ref_statuses = [r.get("status") for r in ref_runs]
            status_differs = cur_statuses[0] != ref_statuses[0] or (
                not ref_repeatable and len(cur_statuses) > 1 and len(ref_statuses) > 1 and cur_statuses[1] != ref_statuses[1]
            )
            comparisons = []
            if ref_repeatable:
                for idx, cr in enumerate(cur_runs):
                    comparisons.append({
                        "current_run": idx + 1,
                        "reference_run": 1,
                        "risk": _compare_numeric_dicts(cr.get("risk"), ref_runs[0].get("risk")),
                        "params": _compare_numeric_dicts(cr.get("params"), ref_runs[0].get("params")),
                        "delta": _compare_numeric_dicts(cr.get("delta"), ref_runs[0].get("delta")),
                    })
            else:
                for idx in range(min(len(cur_runs), len(ref_runs))):
                    comparisons.append({
                        "current_run": idx + 1,
                        "reference_run": idx + 1,
                        "risk": _compare_numeric_dicts(cur_runs[idx].get("risk"), ref_runs[idx].get("risk")),
                        "params": _compare_numeric_dicts(cur_runs[idx].get("params"), ref_runs[idx].get("params")),
                        "delta": _compare_numeric_dicts(cur_runs[idx].get("delta"), ref_runs[idx].get("delta")),
                    })
            all_abs = [c[part]["max_abs_diff"] for c in comparisons for part in ("risk", "params", "delta")]
            all_rel = [c[part]["max_rel_diff"] for c in comparisons for part in ("risk", "params", "delta")]
            fit_report = {
                "status": "fit_status_differs" if status_differs else "compared",
                "fit_status_differs": status_differs,
                "current_statuses": cur_statuses,
                "reference_statuses": ref_statuses,
                "reference_local_repeatable": ref_repeatable,
                "current_local_repeatable": bool(cur_fit.get("local_repeatable", False)),
                "current_local_repeat_max_abs_diff": cur_fit.get("local_repeat_max_abs_diff"),
                "max_abs_diff": max(all_abs) if all_abs else 0.0,
                "max_rel_diff": max(all_rel) if all_rel else 0.0,
                "comparisons": comparisons,
            }

    exit_code = 1 if counts["inconsistent"] > 0 else 0
    report = {
        "language": "python",
        "exit_code": exit_code,
        "formula_summary": {
            "counts": counts,
            "max_abs_diff": max_abs_diff,
            "max_rel_diff": max_rel_diff,
            "overall": "inconsistent" if exit_code == 1 else "consistent",
        },
        "fit_summary": fit_report,
        "formula_details": formula_report,
        "environment": current.get("environment", {}),
    }
    return _sanitize_json(report), exit_code


def main() -> int:
    parser = argparse.ArgumentParser(description="Compute and compare Python reference outputs.")
    parser.add_argument("--inputs", default="reference_inputs.json", help="Path to reference_inputs.json")
    parser.add_argument("--fit-csv", default="fit_input.csv", help="Path to fit_input.csv")
    parser.add_argument("--reference", default=None, help="Path to reference JSON for comparison")
    parser.add_argument("--out", required=True, help="Output JSON path")
    parser.add_argument("--write-reference", default=None, help="Optional path to write computed reference JSON")
    parser.add_argument("--current-json", default=None, help="Optional precomputed current JSON (for negative controls)")
    parser.add_argument("--work-dir", default=None, help="Optional working directory for M1 fit")
    args = parser.parse_args()

    out_path = Path(args.out)
    out_path.parent.mkdir(parents=True, exist_ok=True)

    try:
        if args.current_json:
            current = json.loads(Path(args.current_json).read_text(encoding="utf-8"))
        else:
            work_dir = Path(args.work_dir) if args.work_dir else None
            current = compute_current(Path(args.inputs), Path(args.fit_csv), work_dir=work_dir)

        if args.write_reference:
            ref_out = Path(args.write_reference)
            ref_out.parent.mkdir(parents=True, exist_ok=True)
            ref_out.write_text(json.dumps(current, indent=2) + "\n", encoding="utf-8")

        if args.reference is None:
            out_path.write_text(json.dumps(current, indent=2) + "\n", encoding="utf-8")
            return 0

        ref_path = Path(args.reference)
        if not ref_path.is_file():
            err = {"error": f"Reference file not found: {ref_path}", "exit_code": 2}
            out_path.write_text(json.dumps(err, indent=2) + "\n", encoding="utf-8")
            return 2

        reference = json.loads(ref_path.read_text(encoding="utf-8"))
        report, code = compare_results(current, reference)
        out_path.write_text(json.dumps(report, indent=2) + "\n", encoding="utf-8")
        return code
    except Exception as exc:
        err = {"error": f"{type(exc).__name__}: {exc}", "exit_code": 2}
        out_path.write_text(json.dumps(err, indent=2) + "\n", encoding="utf-8")
        return 2


if __name__ == "__main__":
    raise SystemExit(main())

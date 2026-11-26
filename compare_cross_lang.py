"""Cross-language (Python vs R) formula comparison script."""
from __future__ import annotations

import argparse
import json
import math
from pathlib import Path

FORMULA_KEYS = ("D_s", "D_u", "K", "original", "corrected", "D_tol")
PROB_KEYS = ("K", "original", "corrected")
ABS_TOL = 1e-9
REL_TOL = 1e-9
REL_THRESHOLD = 1e-6


def _is_finite_number(val) -> bool:
    if isinstance(val, bool) or not isinstance(val, (int, float)):
        return False
    return math.isfinite(float(val))


def _extract_formula_map(data: dict, label: str) -> dict[str, dict]:
    if isinstance(data.get("formula"), dict):
        return data["formula"]
    if isinstance(data.get("formula_details"), dict):
        extracted: dict[str, dict] = {}
        for cid, case_obj in data["formula_details"].items():
            if not isinstance(case_obj, dict):
                raise ValueError(f"{label} formula_details case '{cid}' is not an object.")
            extracted[cid] = {}
            for k, entry in case_obj.items():
                if isinstance(entry, dict) and "current" in entry:
                    extracted[cid][k] = entry["current"]
                else:
                    extracted[cid][k] = entry
        return extracted
    raise ValueError(f"{label} JSON missing both 'formula' and 'formula_details' sections.")


def compare_formula_value(key: str, py_val, r_val) -> dict:
    if py_val == "not_applicable" or r_val == "not_applicable":
        return {
            "status": "not_compared",
            "python": py_val,
            "r": r_val,
            "abs_diff": None,
            "rel_diff": None,
            "ref_below_1e6": False,
        }
    if not _is_finite_number(py_val) or not _is_finite_number(r_val):
        return {
            "status": "numerical_failure",
            "python": py_val,
            "r": r_val,
            "abs_diff": None,
            "rel_diff": None,
            "ref_below_1e6": False,
        }
    py_f = float(py_val)
    r_f = float(r_val)
    if key in PROB_KEYS and (py_f < 0.0 or py_f > 1.0 or r_f < 0.0 or r_f > 1.0):
        return {
            "status": "numerical_failure",
            "python": py_f,
            "r": r_f,
            "abs_diff": abs(py_f - r_f),
            "rel_diff": None,
            "ref_below_1e6": abs(r_f) < REL_THRESHOLD,
        }
    abs_diff = abs(py_f - r_f)
    rel_diff = (abs_diff / abs(r_f)) if abs(r_f) > 0.0 else (0.0 if abs_diff == 0.0 else None)
    ref_below = abs(r_f) < REL_THRESHOLD
    ok = (abs_diff <= ABS_TOL) or (abs(r_f) >= REL_THRESHOLD and rel_diff is not None and rel_diff <= REL_TOL)
    return {
        "status": "consistent" if ok else "inconsistent",
        "python": py_f,
        "r": r_f,
        "abs_diff": abs_diff,
        "rel_diff": rel_diff,
        "ref_below_1e6": ref_below,
    }


def compare_cross_lang(py_data: dict, r_data: dict) -> tuple[dict, int]:
    py_formula = _extract_formula_map(py_data, "Python")
    r_formula = _extract_formula_map(r_data, "R")

    py_cases = set(py_formula.keys())
    r_cases = set(r_formula.keys())
    if py_cases != r_cases:
        missing_in_r = sorted(py_cases - r_cases)
        missing_in_py = sorted(r_cases - py_cases)
        return {
            "status": "error",
            "error": f"Case mismatch between Python and R (missing_in_r={missing_in_r}, missing_in_py={missing_in_py}).",
            "exit_code": 2,
        }, 2

    counts = {"consistent": 0, "inconsistent": 0, "numerical_failure": 0, "not_compared": 0, "ref_below_1e6": 0}
    max_abs_diff = 0.0
    max_rel_diff = 0.0
    details: dict[str, dict] = {}
    inconsistent_items: list[dict] = []

    for cid in py_formula.keys():
        py_case = py_formula[cid]
        r_case = r_formula[cid]
        if not isinstance(py_case, dict) or not isinstance(r_case, dict):
            return {"status": "error", "error": f"Case '{cid}' is not an object.", "exit_code": 2}, 2
        case_out = {}
        for k in FORMULA_KEYS:
            if k not in py_case:
                return {"status": "error", "error": f"Python missing key '{k}' in case '{cid}'.", "exit_code": 2}, 2
            if k not in r_case:
                return {"status": "error", "error": f"R missing key '{k}' in case '{cid}'.", "exit_code": 2}, 2
            entry = compare_formula_value(k, py_case[k], r_case[k])
            case_out[k] = entry
            st = entry["status"]
            if st == "consistent":
                counts["consistent"] += 1
            elif st == "not_compared":
                counts["not_compared"] += 1
            elif st == "numerical_failure":
                counts["numerical_failure"] += 1
                counts["inconsistent"] += 1
                inconsistent_items.append({"case": cid, "key": k, **entry})
            else:
                counts["inconsistent"] += 1
                inconsistent_items.append({"case": cid, "key": k, **entry})
            if entry["ref_below_1e6"]:
                counts["ref_below_1e6"] += 1
            if entry["abs_diff"] is not None and entry["abs_diff"] > max_abs_diff:
                max_abs_diff = entry["abs_diff"]
            if entry["rel_diff"] is not None and entry["rel_diff"] > max_rel_diff:
                max_rel_diff = entry["rel_diff"]
        details[cid] = case_out

    exit_code = 1 if counts["inconsistent"] > 0 else 0
    overall = "inconsistent" if exit_code == 1 else "consistent"
    return {
        "status": overall,
        "exit_code": exit_code,
        "formula_summary": {
            "counts": counts,
            "max_abs_diff": max_abs_diff,
            "max_rel_diff": max_rel_diff,
            "overall": overall,
        },
        "inconsistent_items": inconsistent_items,
        "formula_details": details,
    }, exit_code


def main() -> int:
    parser = argparse.ArgumentParser(description="Compare Python and R formula outputs.")
    parser.add_argument("--python-json", required=True, help="Path to Python reference or compare JSON")
    parser.add_argument("--r-json", required=True, help="Path to R reference or compare JSON")
    parser.add_argument("--out", required=True, help="Output JSON path")
    args = parser.parse_args()

    out_path = Path(args.out)
    out_path.parent.mkdir(parents=True, exist_ok=True)
    py_path = Path(args.python_json)
    r_path = Path(args.r_json)

    py_exists = py_path.is_file()
    r_exists = r_path.is_file()
    if not py_exists or not r_exists:
        missing = []
        if not py_exists:
            missing.append("python")
        if not r_exists:
            missing.append("r")
        report = {
            "status": "not_compared",
            "exit_code": 0,
            "missing": missing,
            "python_json": str(py_path),
            "r_json": str(r_path),
        }
        out_path.write_text(json.dumps(report, indent=2) + "\n", encoding="utf-8")
        print("not_compared")
        return 0

    try:
        py_data = json.loads(py_path.read_text(encoding="utf-8"))
        r_data = json.loads(r_path.read_text(encoding="utf-8"))
        report, code = compare_cross_lang(py_data, r_data)
        out_path.write_text(json.dumps(report, indent=2) + "\n", encoding="utf-8")
        print(report["status"])
        return code
    except Exception as exc:
        err = {"status": "error", "error": f"{type(exc).__name__}: {exc}", "exit_code": 2}
        out_path.write_text(json.dumps(err, indent=2) + "\n", encoding="utf-8")
        print("error")
        return 2


if __name__ == "__main__":
    raise SystemExit(main())

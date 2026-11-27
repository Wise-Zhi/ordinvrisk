"""Compare reproduced numbers.csv against the Windows reference numbers.csv."""
from __future__ import annotations

import argparse
import csv
import json
import math
import re
import sys
from pathlib import Path

INT_RE = re.compile(r"^[+-]?\d+$")
ABS_TOL = 1e-9
REL_TOL = 1e-9
REL_REF_MIN = 1e-6


def compare_csv_value(ref_raw: str, act_raw: str) -> dict:
    ref_s = ref_raw.strip()
    act_s = act_raw.strip()

    # Exact integer check when both are integer literals
    if INT_RE.match(ref_s) and INT_RE.match(act_s):
        ri = int(ref_s)
        ai = int(act_s)
        diff = abs(ai - ri)
        status = "consistent" if ri == ai else "inconsistent"
        return {
            "kind": "int",
            "ref": ri,
            "actual": ai,
            "abs_diff": diff,
            "rel_diff": None,
            "status": status,
        }

    # Try float comparison
    try:
        rf = float(ref_s)
        af = float(act_s)
        is_num = True
    except ValueError:
        is_num = False

    if is_num:
        ref_nan = math.isnan(rf)
        act_nan = math.isnan(af)
        if ref_nan or act_nan:
            ok = ref_nan and act_nan
            return {
                "kind": "float",
                "ref": ref_s,
                "actual": act_s,
                "abs_diff": None,
                "rel_diff": None,
                "status": "consistent" if ok else "inconsistent",
            }
        ref_inf = math.isinf(rf)
        act_inf = math.isinf(af)
        if ref_inf or act_inf:
            ok = ref_inf and act_inf and (rf == af)
            return {
                "kind": "float",
                "ref": ref_s,
                "actual": act_s,
                "abs_diff": None,
                "rel_diff": None,
                "status": "consistent" if ok else "inconsistent",
            }
        # If reference was an integer literal (e.g. a count) and actual is float, require exact equality
        if INT_RE.match(ref_s):
            ri = int(ref_s)
            abs_diff = abs(af - float(ri))
            ok = (af == float(ri)) and af.is_integer()
            return {
                "kind": "int_vs_float",
                "ref": ri,
                "actual": af,
                "abs_diff": abs_diff,
                "rel_diff": (abs_diff / abs(ri)) if abs(ri) >= REL_REF_MIN else None,
                "status": "consistent" if ok else "inconsistent",
            }
        abs_diff = abs(af - rf)
        rel_diff = (abs_diff / abs(rf)) if abs(rf) >= REL_REF_MIN else None
        ok = (abs_diff <= ABS_TOL) or (rel_diff is not None and rel_diff <= REL_TOL)
        return {
            "kind": "float",
            "ref": rf,
            "actual": af,
            "abs_diff": abs_diff,
            "rel_diff": rel_diff,
            "status": "consistent" if ok else "inconsistent",
        }

    # Exact string comparison
    ok = (ref_s == act_s)
    return {
        "kind": "str",
        "ref": ref_s,
        "actual": act_s,
        "abs_diff": None,
        "rel_diff": None,
        "status": "consistent" if ok else "inconsistent",
    }


def load_numbers_csv(path: Path) -> tuple[list[str], dict[str, dict[str, str]], list[str]]:
    rows: dict[str, dict[str, str]] = {}
    duplicates: list[str] = []
    with path.open("r", encoding="utf-8", newline="") as fh:
        reader = csv.DictReader(fh)
        fieldnames = list(reader.fieldnames or [])
        if "id" not in fieldnames or "value" not in fieldnames:
            raise ValueError(f"{path} missing required columns 'id' and 'value': {fieldnames}")
        for row in reader:
            rid = row["id"]
            if rid in rows:
                duplicates.append(rid)
            rows[rid] = dict(row)
    return fieldnames, rows, duplicates


def main() -> int:
    parser = argparse.ArgumentParser(description="Compare numbers.csv against Windows reference.")
    parser.add_argument("--reference", required=True, help="Path to reference_windows_numbers.csv")
    parser.add_argument("--actual", required=True, help="Path to reproduced output/numbers.csv")
    parser.add_argument("--out", required=True, help="Path to output JSON report")
    args = parser.parse_args()

    ref_path = Path(args.reference)
    act_path = Path(args.actual)
    out_path = Path(args.out)

    if not ref_path.is_file() or not act_path.is_file():
        report = {
            "status": "not_compared",
            "reason": "missing_input_file",
            "reference_exists": ref_path.is_file(),
            "actual_exists": act_path.is_file(),
        }
        out_path.parent.mkdir(parents=True, exist_ok=True)
        out_path.write_text(json.dumps(report, indent=2) + "\n", encoding="utf-8")
        print("status=not_compared reason=missing_input_file")
        return 2

    ref_cols, ref_rows, ref_dups = load_numbers_csv(ref_path)
    act_cols, act_rows, act_dups = load_numbers_csv(act_path)

    ref_ids = set(ref_rows.keys())
    act_ids = set(act_rows.keys())
    missing_ids = sorted(ref_ids - act_ids)
    extra_ids = sorted(act_ids - ref_ids)
    common_ids = sorted(ref_ids & act_ids)

    items: dict[str, dict] = {}
    inconsistent_ids: list[str] = []
    max_abs = 0.0
    max_rel = 0.0

    for rid in common_ids:
        rrow = ref_rows[rid]
        arow = act_rows[rid]
        cmp_val = compare_csv_value(rrow["value"], arow["value"])
        loc_match = rrow.get("location", "") == arow.get("location", "")
        if not loc_match:
            cmp_val["status"] = "inconsistent"
            cmp_val["location_ref"] = rrow.get("location", "")
            cmp_val["location_actual"] = arow.get("location", "")
        items[rid] = cmp_val
        if cmp_val["status"] != "consistent":
            inconsistent_ids.append(rid)
        if isinstance(cmp_val.get("abs_diff"), (int, float)):
            if cmp_val["abs_diff"] > max_abs:
                max_abs = float(cmp_val["abs_diff"])
        if isinstance(cmp_val.get("rel_diff"), (int, float)):
            if cmp_val["rel_diff"] > max_rel:
                max_rel = float(cmp_val["rel_diff"])

    for rid in missing_ids:
        items[rid] = {
            "kind": "missing_row",
            "ref": ref_rows[rid]["value"],
            "actual": None,
            "abs_diff": None,
            "rel_diff": None,
            "status": "inconsistent",
        }
    for rid in extra_ids:
        items[rid] = {
            "kind": "extra_row",
            "ref": None,
            "actual": act_rows[rid]["value"],
            "abs_diff": None,
            "rel_diff": None,
            "status": "inconsistent",
        }

    overall_ok = (
        not missing_ids
        and not extra_ids
        and not inconsistent_ids
        and not ref_dups
        and not act_dups
        and ref_cols == act_cols
    )
    status = "consistent" if overall_ok else "inconsistent"

    report = {
        "status": status,
        "reference": str(ref_path),
        "actual": str(act_path),
        "tolerances": {"abs_tol": ABS_TOL, "rel_tol": REL_TOL, "rel_ref_min": REL_REF_MIN},
        "summary": {
            "ref_row_count": len(ref_rows),
            "actual_row_count": len(act_rows),
            "common_count": len(common_ids),
            "missing_count": len(missing_ids),
            "extra_count": len(extra_ids),
            "inconsistent_value_count": len(inconsistent_ids),
            "columns_match": ref_cols == act_cols,
            "ref_duplicates": ref_dups,
            "actual_duplicates": act_dups,
            "max_abs_diff": max_abs,
            "max_rel_diff": max_rel,
        },
        "missing_ids": missing_ids,
        "extra_ids": extra_ids,
        "inconsistent_ids": inconsistent_ids,
        "items": items,
    }
    out_path.parent.mkdir(parents=True, exist_ok=True)
    out_path.write_text(json.dumps(report, indent=2) + "\n", encoding="utf-8")
    print(
        f"status={status} common={len(common_ids)} missing={len(missing_ids)} "
        f"extra={len(extra_ids)} inconsistent={len(inconsistent_ids)} "
        f"max_abs={max_abs:.3e} max_rel={max_rel:.3e}"
    )
    return 0 if overall_ok else 1


if __name__ == "__main__":
    raise SystemExit(main())

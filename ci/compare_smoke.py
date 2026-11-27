"""Compare simulation smoke JSON outputs against Windows reference outputs."""
from __future__ import annotations

import argparse
import json
import math
from pathlib import Path

ABS_TOL = 1e-9
REL_TOL = 1e-9
REL_REF_MIN = 1e-6

# Runtime-only timing leaf keys (key existence is still verified, values are not_compared)
TIMING_KEYS = {"summary.wall_seconds"}

EXPECTED_FILES = [
    "s02/study_02_output.json",
    "s03/study_03_output.json",
    "s04/study_04_output.json",
    "s06/study_06_output.json",
]


def flatten_json(obj, prefix: str = "") -> dict[str, object]:
    out: dict[str, object] = {}
    if isinstance(obj, dict):
        if not obj:
            out[prefix or "<root>"] = {}
            return out
        for k in sorted(obj.keys()):
            child = f"{prefix}.{k}" if prefix else str(k)
            out.update(flatten_json(obj[k], child))
    elif isinstance(obj, list):
        if not obj:
            out[prefix or "<root>"] = []
            return out
        for idx, item in enumerate(obj):
            child = f"{prefix}[{idx}]"
            out.update(flatten_json(item, child))
    else:
        out[prefix or "<root>"] = obj
    return out


def compare_leaf(key_path: str, ref_val, act_val) -> dict:
    if key_path in TIMING_KEYS:
        return {
            "kind": "timing",
            "ref": ref_val,
            "actual": act_val,
            "abs_diff": None,
            "rel_diff": None,
            "status": "not_compared",
        }

    # None / null
    if ref_val is None or act_val is None:
        ok = (ref_val is None) and (act_val is None)
        return {
            "kind": "null",
            "ref": ref_val,
            "actual": act_val,
            "abs_diff": None,
            "rel_diff": None,
            "status": "consistent" if ok else "inconsistent",
        }

    # Bool (must check before int, since bool is a subclass of int in Python)
    if isinstance(ref_val, bool) or isinstance(act_val, bool):
        ok = isinstance(ref_val, bool) and isinstance(act_val, bool) and (ref_val == act_val)
        return {
            "kind": "bool",
            "ref": ref_val,
            "actual": act_val,
            "abs_diff": None,
            "rel_diff": None,
            "status": "consistent" if ok else "inconsistent",
        }

    # String
    if isinstance(ref_val, str) or isinstance(act_val, str):
        ok = isinstance(ref_val, str) and isinstance(act_val, str) and (ref_val == act_val)
        return {
            "kind": "str",
            "ref": ref_val,
            "actual": act_val,
            "abs_diff": None,
            "rel_diff": None,
            "status": "consistent" if ok else "inconsistent",
        }

    # Empty dict/list structural leaves
    if isinstance(ref_val, (dict, list)) or isinstance(act_val, (dict, list)):
        ok = (type(ref_val) is type(act_val)) and (ref_val == act_val)
        return {
            "kind": "empty_container",
            "ref": ref_val,
            "actual": act_val,
            "abs_diff": None,
            "rel_diff": None,
            "status": "consistent" if ok else "inconsistent",
        }

    # Exact integer
    if isinstance(ref_val, int) and isinstance(act_val, int):
        diff = abs(act_val - ref_val)
        return {
            "kind": "int",
            "ref": ref_val,
            "actual": act_val,
            "abs_diff": diff,
            "rel_diff": None,
            "status": "consistent" if ref_val == act_val else "inconsistent",
        }

    # Int vs float mismatch (e.g. MC count became float)
    if isinstance(ref_val, int) and isinstance(act_val, float):
        abs_diff = abs(act_val - float(ref_val))
        ok = (act_val == float(ref_val)) and act_val.is_integer()
        return {
            "kind": "int_vs_float",
            "ref": ref_val,
            "actual": act_val,
            "abs_diff": abs_diff,
            "rel_diff": (abs_diff / abs(ref_val)) if abs(ref_val) >= REL_REF_MIN else None,
            "status": "consistent" if ok else "inconsistent",
        }

    # Float comparison (or float ref with int actual)
    rf = float(ref_val)
    af = float(act_val)
    ref_nan = math.isnan(rf)
    act_nan = math.isnan(af)
    if ref_nan or act_nan:
        ok = ref_nan and act_nan
        return {
            "kind": "float",
            "ref": str(rf),
            "actual": str(af),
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
            "ref": str(rf),
            "actual": str(af),
            "abs_diff": None,
            "rel_diff": None,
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


def main() -> int:
    parser = argparse.ArgumentParser(description="Compare simulation smoke outputs against Windows reference.")
    parser.add_argument("--reference-dir", required=True, help="Directory containing reference s02/s03/s04/s06 JSONs")
    parser.add_argument("--actual-dir", required=True, help="Directory containing actual smoke output JSONs")
    parser.add_argument("--out", required=True, help="Path to output JSON report")
    args = parser.parse_args()

    ref_dir = Path(args.reference_dir)
    act_dir = Path(args.actual_dir)
    out_path = Path(args.out)

    missing_files = [rel for rel in EXPECTED_FILES if not (ref_dir / rel).is_file() or not (act_dir / rel).is_file()]
    if missing_files:
        report = {
            "status": "not_compared",
            "reason": "missing_input_file",
            "missing_files": missing_files,
        }
        out_path.parent.mkdir(parents=True, exist_ok=True)
        out_path.write_text(json.dumps(report, indent=2) + "\n", encoding="utf-8")
        print(f"status=not_compared missing_files={missing_files}")
        return 2

    per_file = {}
    all_ok = True
    total_leaves = 0
    total_inconsistent = 0
    total_missing_keys = 0
    total_extra_keys = 0
    global_max_abs = 0.0
    global_max_rel = 0.0

    for rel in EXPECTED_FILES:
        ref_doc = json.loads((ref_dir / rel).read_text(encoding="utf-8"))
        act_doc = json.loads((act_dir / rel).read_text(encoding="utf-8"))
        ref_flat = flatten_json(ref_doc)
        act_flat = flatten_json(act_doc)

        ref_keys = set(ref_flat.keys())
        act_keys = set(act_flat.keys())
        missing_keys = sorted(ref_keys - act_keys)
        extra_keys = sorted(act_keys - ref_keys)
        common_keys = sorted(ref_keys & act_keys)

        leaves = {}
        inconsistent_keys = []
        file_max_abs = 0.0
        file_max_rel = 0.0

        for k in common_keys:
            res = compare_leaf(k, ref_flat[k], act_flat[k])
            leaves[k] = res
            if res["status"] == "inconsistent":
                inconsistent_keys.append(k)
            if isinstance(res.get("abs_diff"), (int, float)):
                if res["abs_diff"] > file_max_abs:
                    file_max_abs = float(res["abs_diff"])
            if isinstance(res.get("rel_diff"), (int, float)):
                if res["rel_diff"] > file_max_rel:
                    file_max_rel = float(res["rel_diff"])

        for k in missing_keys:
            leaves[k] = {"kind": "missing_key", "ref": ref_flat[k], "actual": None, "abs_diff": None, "rel_diff": None, "status": "inconsistent"}
        for k in extra_keys:
            leaves[k] = {"kind": "extra_key", "ref": None, "actual": act_flat[k], "abs_diff": None, "rel_diff": None, "status": "inconsistent"}

        file_ok = not missing_keys and not extra_keys and not inconsistent_keys
        if not file_ok:
            all_ok = False
        total_leaves += len(common_keys)
        total_inconsistent += len(inconsistent_keys)
        total_missing_keys += len(missing_keys)
        total_extra_keys += len(extra_keys)
        global_max_abs = max(global_max_abs, file_max_abs)
        global_max_rel = max(global_max_rel, file_max_rel)

        per_file[rel] = {
            "status": "consistent" if file_ok else "inconsistent",
            "common_leaf_count": len(common_keys),
            "missing_keys": missing_keys,
            "extra_keys": extra_keys,
            "inconsistent_keys": inconsistent_keys,
            "max_abs_diff": file_max_abs,
            "max_rel_diff": file_max_rel,
            "leaves": leaves,
        }

    status = "consistent" if all_ok else "inconsistent"
    report = {
        "status": status,
        "reference_dir": str(ref_dir),
        "actual_dir": str(act_dir),
        "tolerances": {"abs_tol": ABS_TOL, "rel_tol": REL_TOL, "rel_ref_min": REL_REF_MIN},
        "timing_keys_not_compared": sorted(TIMING_KEYS),
        "summary": {
            "files_compared": len(EXPECTED_FILES),
            "total_common_leaves": total_leaves,
            "total_missing_keys": total_missing_keys,
            "total_extra_keys": total_extra_keys,
            "total_inconsistent_leaves": total_inconsistent,
            "max_abs_diff": global_max_abs,
            "max_rel_diff": global_max_rel,
        },
        "files": per_file,
    }
    out_path.parent.mkdir(parents=True, exist_ok=True)
    out_path.write_text(json.dumps(report, indent=2) + "\n", encoding="utf-8")
    print(
        f"status={status} files={len(EXPECTED_FILES)} leaves={total_leaves} "
        f"missing_keys={total_missing_keys} extra_keys={total_extra_keys} "
        f"inconsistent={total_inconsistent} max_abs={global_max_abs:.3e} max_rel={global_max_rel:.3e}"
    )
    return 0 if all_ok else 1


if __name__ == "__main__":
    raise SystemExit(main())

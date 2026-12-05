"""Compare reduced-scale outputs with the packaged Windows references."""

import argparse
import csv
import importlib.util
import json
import math
from pathlib import Path
import re


FILES = {
    "s13": ("cells.json", "metrics.json"),
    "s15": ("hard_conditions.json", "lavaan_lrt.csv", "lavaan_models.csv"),
    "s16": ("failure_diagnostics.json",),
    "s17": (
        "Aw_000000.request.json",
        "Aw_000000.result.json",
        "Aw_1_cov.csv",
        "Aw_1_delta.csv",
        "Aw_1_mapping.csv",
        "Aw_1_parameters.csv",
        "Aw_1_th.csv",
        "Aw_2_cov.csv",
        "Aw_2_delta.csv",
        "Aw_2_mapping.csv",
        "Aw_2_parameters.csv",
        "Aw_2_th.csv",
        "BC_000000.request.json",
        "BC_000000.result.json",
        "B_1_cov.csv",
        "B_1_delta.csv",
        "B_1_mapping.csv",
        "B_1_parameters.csv",
        "B_1_th.csv",
        "B_2_cov.csv",
        "B_2_delta.csv",
        "B_2_mapping.csv",
        "B_2_negative_cov.csv",
        "B_2_negative_delta.csv",
        "B_2_negative_mapping.csv",
        "B_2_negative_th.csv",
        "B_2_parameters.csv",
        "B_2_th.csv",
        "Bpsi_000000.request.json",
        "Bpsi_000000.result.json",
        "Bpsi_1_parameters.csv",
        "Bpsi_2_parameters.csv",
        "Bpsi_status.csv",
        "D_000000.request.json",
        "D_000000.result.json",
        "analytic.json",
        "decisions.csv",
        "fit_summary.csv",
        "gate.csv",
        "lrt_M0.csv",
        "lrt_M3.csv",
        "mc_counts.json",
        "negative_swapped_labels.csv",
        "published_000000.request.json",
        "published_000000.result.json",
        "release_1.lav",
        "release_2.lav",
        "scenario_parameters.json",
        "score_1.csv",
        "score_2.csv",
        "section_3_3.json",
        "selection.csv",
    ),
    "s18": ("records.json", "summary.json"),
    "s19": ("backends.json", "condition_01/records.json"),
}
TIMING = {
    "cpu_seconds", "wall_seconds", "exact_wall_seconds", "mc_cpu_seconds",
    "cpu_fit", "cpu_d1", "cpu_d2", "cpu_ps", "cpu_hess_check",
}


def read_json(path):
    return json.loads(path.read_text(encoding="utf-8"))


def without_timing(value):
    if isinstance(value, dict):
        return {key: without_timing(child) for key, child in value.items() if key not in TIMING}
    if isinstance(value, list):
        return [without_timing(child) for child in value]
    return value


def csv_value(cell):
    if cell in ("TRUE", "True", "FALSE", "False"):
        return cell.lower() == "true"
    if cell == "NA":
        return None
    if re.fullmatch(r"-?(?:0|[1-9][0-9]*)", cell):
        return int(cell)
    if re.fullmatch(r"-?(?:[0-9]+(?:\.[0-9]*)?|\.[0-9]+)(?:[eE][+-]?[0-9]+)?", cell):
        return float(cell)
    if cell.startswith("["):
        try:
            return json.loads(cell)
        except json.JSONDecodeError:
            return cell
    return cell


def read_output(path):
    if path.suffix == ".lav":
        return path.read_text(encoding="utf-8")
    if path.suffix == ".json":
        return without_timing(read_json(path))
    with path.open(encoding="utf-8-sig", newline="") as stream:
        reader = csv.DictReader(stream)
        if not reader.fieldnames or len(set(reader.fieldnames)) != len(reader.fieldnames):
            raise ValueError(f"Invalid CSV header: {path}")
        rows = []
        for row in reader:
            if None in row or None in row.values():
                raise ValueError(f"Invalid CSV row: {path}")
            rows.append({key: csv_value(value) for key, value in row.items()})
        return rows


def compare_field(key, expected, observed, shared, relative_tol):
    row = shared.compare_leaf(key, expected, observed)
    if relative_tol is None or type(expected) not in (int, float) or type(observed) not in (int, float):
        return row
    if not (math.isfinite(expected) and math.isfinite(observed)):
        return row
    absolute = abs(observed - expected)
    if abs(expected) < shared.REL_REF_MIN:
        return {**row, "rel_diff": None, "tolerance": shared.ABS_TOL,
                "status": "consistent" if absolute <= shared.ABS_TOL else "inconsistent"}
    relative = absolute / abs(expected)
    return {**row, "rel_diff": relative, "tolerance": relative_tol,
            "status": "consistent" if relative <= relative_tol else "inconsistent"}


def compare(reference, actual, shared, relative_tol=None, field_patterns=()):
    expected = shared.flatten_json(reference)
    observed = shared.flatten_json(actual)
    rows = {}
    for key in sorted(expected.keys() & observed.keys()):
        tolerance = relative_tol if any(pattern.fullmatch(key) for pattern in field_patterns) else None
        rows[key] = compare_field(key, expected[key], observed[key], shared, tolerance)
    missing = sorted(expected.keys() - observed.keys())
    extra = sorted(observed.keys() - expected.keys())
    failed = [key for key, row in rows.items() if row["status"] != "consistent"]
    return {"passed": not (missing or extra or failed), "missing": missing,
            "extra": extra, "failed": failed, "fields": rows}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--reference-dir", type=Path, required=True)
    parser.add_argument("--actual-dir", type=Path, required=True)
    parser.add_argument("--out", type=Path, required=True)
    parser.add_argument("--study", choices=FILES, nargs="+", required=True)
    parser.add_argument("--platform", choices=("Windows", "Linux", "macOS"), default="Windows")
    parser.add_argument("--config", type=Path, default=Path(__file__).with_name("smoke_tolerances.json"))
    args = parser.parse_args()
    relative_tol = None
    field_rules = []
    if args.platform in ("Linux", "macOS") and {"s15", "s17", "s18", "s19"}.intersection(args.study):
        cross_platform = read_json(args.config)["lavaan_cross_platform"]
        relative_tol = cross_platform["relative_tolerance"]
        if relative_tol is not None and not 0 < relative_tol <= 1e-3:
            raise ValueError("Invalid lavaan cross-platform relative tolerance")
        field_rules = [(re.compile(rule["file"]), re.compile(rule["pattern"]))
                       for rule in cross_platform["fields"]]

    spec = importlib.util.spec_from_file_location(
        "smoke_comparison_module", Path(__file__).resolve().with_name("compare_smoke.py"))
    shared = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(shared)
    results = {}
    for study in args.study:
        for name in FILES[study]:
            rel = f"{study}/{name}"
            try:
                reference = read_json(args.reference_dir / (rel + ".json"))
                field_patterns = [pattern for file, pattern in field_rules if file.fullmatch(rel)]
                results[rel] = compare(reference, read_output(args.actual_dir / rel), shared,
                                       relative_tol, field_patterns)
            except (OSError, ValueError) as error:
                results[rel] = {"passed": False, "error": str(error)}
    passed = all(row["passed"] for row in results.values())
    args.out.parent.mkdir(parents=True, exist_ok=True)
    args.out.write_text(json.dumps({"passed": passed, "files": results}, indent=2) + "\n",
                        encoding="utf-8")
    return 0 if passed else 1


if __name__ == "__main__":
    raise SystemExit(main())

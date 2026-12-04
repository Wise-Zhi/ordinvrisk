"""Compare reduced-scale outputs with the packaged Windows references."""

import argparse
import csv
import importlib.util
import json
from pathlib import Path
import re


FILES = {
    "s13": ("cells.json", "metrics.json"),
    "s15": ("hard_conditions.json", "lavaan_lrt.csv", "lavaan_models.csv"),
    "s16": ("failure_diagnostics.json",),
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


def compare(reference, actual, shared):
    expected = shared.flatten_json(reference)
    observed = shared.flatten_json(actual)
    rows = {key: shared.compare_leaf(key, expected[key], observed[key])
            for key in sorted(expected.keys() & observed.keys())}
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
    args = parser.parse_args()

    spec = importlib.util.spec_from_file_location(
        "legacy_smoke_comparison", Path(__file__).resolve().with_name("compare_smoke.py"))
    shared = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(shared)
    results = {}
    for study in args.study:
        for name in FILES[study]:
            rel = f"{study}/{name}"
            try:
                reference = read_json(args.reference_dir / (rel + ".json"))
                results[rel] = compare(reference, read_output(args.actual_dir / rel), shared)
            except (OSError, ValueError) as error:
                results[rel] = {"passed": False, "error": str(error)}
    passed = all(row["passed"] for row in results.values())
    args.out.parent.mkdir(parents=True, exist_ok=True)
    args.out.write_text(json.dumps({"passed": passed, "files": results}, indent=2) + "\n",
                        encoding="utf-8")
    return 0 if passed else 1


if __name__ == "__main__":
    raise SystemExit(main())

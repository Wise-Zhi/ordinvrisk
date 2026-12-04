"""Simulate ordinal data, fit WLSMV models and summarize corrected interval coverage."""

import argparse
import csv
import hashlib
import importlib.util
import json
import os
from pathlib import Path
import subprocess
import sys

for variable in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "BLIS_NUM_THREADS", "NUMEXPR_NUM_THREADS"):
    os.environ.setdefault(variable, "1")

CODE = Path(__file__).resolve().parents[1]
APP = CODE.parents[1] / "ordinvrisk-app/ordinvrisk"


def load(name, path):
    spec = importlib.util.spec_from_file_location(name, path.resolve())
    module = importlib.util.module_from_spec(spec)
    sys.modules[name] = module
    spec.loader.exec_module(module)
    return module


def read(path):
    return json.loads(path.read_text(encoding="utf-8"))


def summarize(protocol, condition, records, config):
    cid = str(condition["id"])
    truth = config["truth_ii"][cid]
    named = protocol.truth_param_named_dict(condition, config["parameters"])
    return protocol.summarize_condition(condition, records, config["truth_i"][cid],
                                        truth["rate"], truth["trials"], named, config["replications"],
                                        config["ml_reference"].get(cid))


def write_inputs(protocol, generator, config, conditions, first, stop, output):
    rows = []
    for condition in conditions:
        cid = condition["id"]
        for rep in range(first, stop):
            cell_id = f"r{rep:03d}_c{cid}"
            seed = protocol.formal_data_seed(cid, rep, config["entropy"])
            ref, foc = protocol.draw_replication_data(generator, condition, seed, config["parameters"])
            data = ref.tobytes() + foc.tobytes()
            path = output / (cell_id + ".bin")
            path.write_bytes(data)
            rows.append({"cell_id": cell_id, "condition": cid, "rep": rep, "model_type": condition["model_type"],
                         "n_r": condition["n_r"], "n_f": condition["n_f"], "data_path": path.as_posix(),
                         "data_sha256": hashlib.sha256(data).hexdigest(),
                         "timeout_sec": config["fit_timeout_seconds"], "kind": "normal"})
    with (output / "inputs.csv").open("w", encoding="utf-8", newline="") as stream:
        writer = csv.DictWriter(stream, fieldnames=list(rows[0]))
        writer.writeheader()
        writer.writerows(rows)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--config", type=Path, default=CODE / "configs/plugin_coverage.json")
    parser.add_argument("--out", type=Path, required=True)
    parser.add_argument("--start-condition", type=int, default=0)
    parser.add_argument("--max-conditions", type=int)
    parser.add_argument("--start-replication", type=int, default=0)
    parser.add_argument("--replications", type=int)
    parser.add_argument("--rscript", default="Rscript")
    args = parser.parse_args()
    config = read(args.config)
    grid = read(args.config.parent / config["grid"])
    stop = config["replications"] if args.replications is None else args.start_replication + args.replications
    if not 0 <= args.start_replication < stop <= config["replications"]:
        parser.error("Invalid replication range.")
    size = len(grid) if args.max_conditions is None else args.max_conditions
    if not 0 <= args.start_condition < len(grid) or size < 1:
        parser.error("Invalid condition range.")
    conditions = grid[args.start_condition:args.start_condition + size]
    output = args.out.resolve()
    output.mkdir(parents=True, exist_ok=True)
    if any(output.iterdir()):
        parser.error("Choose an empty output directory.")
    protocol = load("_coverage_protocol", CODE / "studies/plugin_coverage/protocol.py")
    api = load("_coverage_ordinvrisk", APP / "__init__.py")
    write_inputs(protocol, api.api, config, conditions, args.start_replication, stop, output)
    records_path = output / "records.json"
    subprocess.run([args.rscript, "--vanilla", str(CODE / "R/plugin_coverage.R"),
                    str(output / "inputs.csv"), str(records_path), str(CODE / "R/plugin_coverage_partial.lav")], check=True)
    records = read(records_path)
    stats = [summarize(protocol, cond, [row for row in records if row["condition"] == cond["id"]], config)
             for cond in conditions]
    with (output / "summary.json").open("w", encoding="utf-8") as stream:
        json.dump(stats, stream, indent=2, allow_nan=False)
        stream.write("\n")


if __name__ == "__main__":
    main()

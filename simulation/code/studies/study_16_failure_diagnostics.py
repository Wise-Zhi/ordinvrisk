"""Recompute failure diagnostics and Welch counts on independent conditions."""

import argparse
import importlib.util
import json
import os
from pathlib import Path
import sys
from time import perf_counter, process_time

for variable in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS"):
    os.environ.setdefault(variable, "1")

import numpy as np

CODE = Path(__file__).resolve().parents[1]
REPO = CODE.parents[1]


def load(name, path):
    spec = importlib.util.spec_from_file_location(name, path.resolve())
    module = importlib.util.module_from_spec(spec)
    sys.modules[name] = module
    spec.loader.exec_module(module)
    return module


def read(path):
    return json.loads(path.read_text(encoding="utf-8"))


def compute(app, protocol, design, entropy, replications):
    cpu, wall = process_time(), perf_counter()
    seed = np.random.SeedSequence(entropy, spawn_key=(design["index"],))
    mc = app.mc_check(design["params"], design["nr"], design["nf"], replications, seed)
    mc_cpu = process_time() - cpu
    diagnostics = protocol.diagnostics(app, design)
    warning = app.evaluate(design["params"], design["nr"], design["nf"])["diagnostics"]["warning"]
    return {"design": design, "mc": mc, "diagnostics": diagnostics, "warning": warning,
            "mc_cpu_seconds": mc_cpu, "cpu_seconds": process_time() - cpu,
            "wall_seconds": perf_counter() - wall}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--config", type=Path, default=CODE / "configs/failure_diagnostics.json")
    parser.add_argument("--out", type=Path, required=True)
    parser.add_argument("--start-condition", type=int, default=0)
    parser.add_argument("--max-conditions", type=int)
    parser.add_argument("--replications", type=int)
    parser.add_argument("--training-results", type=Path, help="Full difficult-condition JSON for reconstructing the rule.")
    args = parser.parse_args()
    if args.start_condition < 0 or any(
        value is not None and value <= 0 for value in (args.max_conditions, args.replications)
    ):
        parser.error("Invalid condition or replication limit.")
    app = load("_failure_app", REPO / "ordinvrisk-app/ordinvrisk/__init__.py")
    protocol = load("_failure_protocol", CODE / "studies/failure_diagnostics/protocol.py")
    config = read(args.config)
    designs = read(args.config.parent / config["independent_grid"])["rows"]
    stop = None if args.max_conditions is None else args.start_condition + args.max_conditions
    rule = config["selected_rule"]
    training = None
    if args.training_results is not None:
        history = read(args.training_results)
        if [row["design"]["index"] for row in history] != list(range(228)):
            raise ValueError("The rule reconstruction requires all 228 original conditions in order.")
        training = protocol.select_rule([
            {"index": row["design"]["index"], "diagnostics": protocol.diagnostics(app, row["design"]),
             "reference": row["exact"]["Welch"] if row["design"]["section"] == "small-support"
             else row["mc"]["Welch"] / row["mc"]["R"]}
            for row in history
        ])
        if training["selected"] != rule:
            raise ValueError("Reconstructed rule differs from the recorded diagnostic rule.")
    rows = [compute(app, protocol, design, config["seed"], args.replications or config["replications"])
            for design in designs[args.start_condition:stop]]
    output = protocol.evaluate_independent(rows, rule)
    if training is not None:
        output["training"] = training
    args.out.mkdir(parents=True, exist_ok=True)
    (args.out / "failure_diagnostics.json").write_text(
        json.dumps(output, indent=2, allow_nan=False) + "\n", encoding="utf-8",
    )


if __name__ == "__main__":
    main()

"""Fit multigroup WLSMV models or simulate difficult ordinal conditions."""

import argparse
import importlib.util
import json
import os
from pathlib import Path
import subprocess
import sys

for variable in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS"):
    os.environ.setdefault(variable, "1")

CODE = Path(__file__).resolve().parents[1]
REPO = CODE.parents[1]
ALGORITHMS = CODE / "studies/invariance"


def load(name, path):
    spec = importlib.util.spec_from_file_location(name, path.resolve())
    module = importlib.util.module_from_spec(spec)
    sys.modules[name] = module
    spec.loader.exec_module(module)
    return module


def read_json(path):
    return json.loads(path.read_text(encoding="utf-8"))


def run_hard(config, args, stop):
    app = load("_invariance_app", REPO / "ordinvrisk-app/ordinvrisk/__init__.py")
    exact = load("_invariance_exact", ALGORITHMS / "exact.py")
    mc = load("_invariance_mc", ALGORITHMS / "mc.py")
    work = load("_invariance_hard", ALGORITHMS / "hard.py")
    grid = read_json(args.config.parent / config["hard_grid"])
    rows = [work.run(app, exact, mc, {
        "design": design, "mode": "formal", "kind": "unit",
        "reps": args.replications or config["replications"],
    }) for design in grid[args.start_condition:stop]]
    (args.out / "hard_conditions.json").write_text(
        json.dumps(rows, indent=2, allow_nan=False) + "\n", encoding="utf-8",
    )


def run_lavaan(config, args, stop):
    scales = config["scales"][args.start_condition:stop]
    if not scales:
        raise ValueError("The selected WLSMV condition range is empty.")
    command = [
        args.rscript, "--vanilla", str(CODE / "R/multigroup_invariance.R"),
        str(REPO / "reproduction"), str(args.out.resolve()),
        str(CODE / "R/invariance_models"), "".join(scales),
        config["r_version"], config["lavaan_version"],
    ]
    subprocess.run(command, check=True)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--config", type=Path, default=CODE / "configs/multigroup_invariance.json")
    parser.add_argument("--out", type=Path, required=True)
    parser.add_argument("--component", choices=("all", "hard", "lavaan"), default="all")
    parser.add_argument("--start-condition", type=int, default=0)
    parser.add_argument("--max-conditions", type=int)
    parser.add_argument("--replications", type=int)
    parser.add_argument("--rscript", default="Rscript")
    args = parser.parse_args()
    if args.start_condition < 0 or any(
        value is not None and value <= 0 for value in (args.max_conditions, args.replications)
    ):
        parser.error("Invalid condition or replication limit.")
    config = read_json(args.config)
    stop = None if args.max_conditions is None else args.start_condition + args.max_conditions
    args.out.mkdir(parents=True, exist_ok=True)
    if args.component in ("all", "hard"):
        run_hard(config, args, stop)
    if args.component in ("all", "lavaan"):
        run_lavaan(config, args, stop)


if __name__ == "__main__":
    main()

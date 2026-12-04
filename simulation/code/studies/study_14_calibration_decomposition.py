"""Reproduce the calibration decomposition and benchmark the public risk API."""

import argparse
import csv
import importlib.util
import json
import math
import os
from pathlib import Path
import sys
from time import perf_counter, process_time

for variable in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS",
                 "NUMEXPR_NUM_THREADS", "BLIS_NUM_THREADS"):
    os.environ.setdefault(variable, "1")

import numpy as np

CODE = Path(__file__).resolve().parents[1]
APP = CODE.parents[1] / "ordinvrisk-app" / "ordinvrisk"
SOURCES = Path(__file__).resolve().with_name("calibration_decomposition")
DEFAULT_CONFIG = CODE / "configs/calibration_decomposition.json"


def load(name, path):
    spec = importlib.util.spec_from_file_location(name, path.resolve())
    module = importlib.util.module_from_spec(spec)
    sys.modules[name] = module
    spec.loader.exec_module(module)
    return module


def read(path):
    return json.loads(path.read_text(encoding="utf-8"))


def decomposition(config_path, config, start, stop, replications):
    study = load("_calibration_sim", CODE / "ordinvrisk_sim/__init__.py")
    algorithm = load("_calibration_decomposition", SOURCES / "decompose.py")
    cfg_path = config_path.parent / config["calibration_config"]
    settings = read(cfg_path)
    grid = read(cfg_path.parent / settings["grid"])[start:stop]
    with (config_path.parent / config["published_input"]).open(encoding="utf-8", newline="") as stream:
        published = list(csv.DictReader(stream))[start:stop]
    replay = algorithm.replay(study, grid, published)
    count_rows = []
    total = settings["replications"] if replications is None else replications
    for entry, row in zip(grid, published, strict=True):
        seeds = study.seeds.two_level_spawn(
            settings["seed"], settings["n_conditions"], entry["ordinal"],
            settings["replications"], 0, total,
        )
        counts = study.core.mc(entry["condition"], seeds)
        row.update(mc_welch_rejected=counts["Welch"], mc_R=counts["R"])
        count_rows.append({"ordinal": entry["ordinal"], **counts})
    cells = algorithm.assemble(study, grid, published, replay)
    return {"replay": replay, "conditions": cells, "counts": count_rows,
            "statistics": algorithm.statistics(cells)}


def timing(config_path, config, start, stop, replications, measurements):
    api = load("_calibration_app", APP / "__init__.py")
    benchmark = load("_calibration_benchmark", SOURCES / "benchmark.py")
    designs = read(config_path.parent / config["timing_grid"])[start:stop]
    rows = []
    for design in designs:
        _, j, c, n = design
        params = benchmark.design_params(j, c)
        ref, focal = (api.total_score_moments(params, group) for group in ("r", "f"))
        delta = focal["mean"] - ref["mean"]
        ds = delta / math.sqrt((ref["variance"] + focal["variance"]) / 2)
        methods = {}
        calls = {
            "evaluate": lambda _: api.evaluate(params, n, n),
            "calibration_K": lambda _: api.calibration_K(methods["evaluate"]["estimate"]["D_s"], n, n),
            "evaluate_plus_K": lambda _: api.calibration_K(api.evaluate(params, n, n)["D_s"], n, n),
        }
        for default in config["timing_mc_replications"]:
            size = default if replications is None else min(default, replications)
            entropy = config["timing_large_mc_seed" if default == 100000 else "timing_mc_seed"]

            def mc(heartbeat, size=size, entropy=entropy):
                return api.mc_check(params, n, n, size, np.random.SeedSequence(entropy), heartbeat=heartbeat)

            calls[f"mc_{default}"] = mc
        for name, call in calls.items():
            if measurements:
                if name == "mc_100000" and replications is None:
                    previous = methods["mc_10000"]["samples"]
                    medians = {clock: float(np.median([sample[clock] for sample in previous]))
                               for clock in ("wall", "cpu")}
                    if medians["wall"] > 60:
                        methods[name] = {"status": "extrapolated", "measurements": 0,
                                         **{clock: 10 * value for clock, value in medians.items()}}
                        continue
                repeat_limits = {"mc_10000": 3, "mc_100000": 1}
                repeats = min(measurements, repeat_limits.get(name, 10))
                methods[name] = benchmark.measure(call, lambda _: None, name, repeats, api.api.rate.PATHS.clear)
            else:
                methods[name] = {"estimate": call(None)}
                api.api.rate.PATHS.clear()
        rows.append({"design": design[0], "J": j, "C": c, "n": n, "delta": delta,
                     "D_s": methods["evaluate"]["estimate"]["D_s"], "moment_D_s": ds, "k3_r": ref["k3"],
                     "k3_f": focal["k3"], "methods": methods})
    return {"timing": rows}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--config", type=Path, default=DEFAULT_CONFIG)
    parser.add_argument("--out", type=Path, required=True)
    parser.add_argument("--component", choices=("all", "decomposition", "timing"), default="all")
    parser.add_argument("--start-condition", type=int, default=0)
    parser.add_argument("--max-conditions", type=int)
    parser.add_argument("--replications", type=int)
    parser.add_argument("--timing-measurements", type=int, default=10)
    args = parser.parse_args()
    if args.start_condition < 0 or any(
        value is not None and value <= 0 for value in (args.max_conditions, args.replications)
    ) or args.timing_measurements < 0:
        parser.error("Invalid condition, replication or timing limit.")
    stop = None if args.max_conditions is None else args.start_condition + args.max_conditions
    settings = read(args.config)
    wall_start, cpu_start = perf_counter(), process_time()
    result = {}
    for name, compute in (("decomposition", decomposition), ("timing", timing)):
        if args.component in (name, "all"):
            extra = (args.timing_measurements,) if name == "timing" else ()
            result.update(compute(args.config, settings, args.start_condition, stop, args.replications, *extra))
    result["wall_seconds"] = perf_counter() - wall_start
    result["cpu_seconds"] = process_time() - cpu_start
    args.out.mkdir(parents=True, exist_ok=True)
    (args.out / "output.json").write_text(json.dumps(result, indent=2, allow_nan=False) + "\n",
                                        encoding="utf-8")


if __name__ == "__main__":
    main()

"""Reproduce the grid of group-specific loadings and thresholds."""

import argparse
import importlib.util
import json
from pathlib import Path
import sys
from types import ModuleType


CODE = Path(__file__).resolve().parents[1]
PACKAGE = CODE.parents[1] / "ordinvrisk-app" / "ordinvrisk"
DEFAULT_CONFIG = CODE / "configs" / "group_noninvariance.json"


def load(name, path):
    spec = importlib.util.spec_from_file_location(name, path)
    module = importlib.util.module_from_spec(spec)
    sys.modules[name] = module
    spec.loader.exec_module(module)
    return module


def load_package():
    namespace = ModuleType("_group_risk")
    namespace.__path__ = [str(PACKAGE)]
    sys.modules[namespace.__name__] = namespace
    numerics_dir = PACKAGE / "_numerics"
    load("_group_risk._numerics", numerics_dir / "__init__.py")
    for path in sorted(numerics_dir.glob("*.py")):
        if path.name != "__init__.py":
            name = "_group_risk._numerics." + path.stem
            if name not in sys.modules:
                load(name, path)
    return load("_group_risk.api", PACKAGE / "api.py")


def compute(config_path, max_conditions=None, replications=None, on_part=None):
    api = load_package()
    sources = Path(__file__).resolve().with_name("group_noninvariance")
    conditions, analytic, mc, summary = (
        load("_group_" + name, sources / (name + ".py"))
        for name in ("conditions", "analytic", "mc", "summary")
    )
    config = json.loads(config_path.read_text(encoding="utf-8"))
    rows = conditions.read(config_path.parent / config["grid"])[:max_conditions]
    planned = {row["id"]: row["R"] if replications is None else replications for row in rows}
    parts = []
    for row in rows:
        for start in range(0, planned[row["id"]], config["chunk_size"]):
            stop = min(start + config["chunk_size"], planned[row["id"]])
            seeds = mc.slice_seeds(mc.FORMAL_ENTROPY, row["seed_position"], start, stop)
            result = mc.simulation(api, row, seeds)
            result.update({key: row[key] for key in ("id", "parameter_sha", "seed_position")})
            result.update(start=start, stop=stop)
            if start == 0:
                result["analytic"] = analytic.compute(api, row, config["diagnostic"])
            parts.append(result)
            if on_part is not None:
                on_part(result)
    cells = summary.aggregate(rows, planned, parts, api.core.wilson, analytic.METHODS)
    return cells, summary.summarize(cells, analytic.METHODS, [])


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--config", type=Path, default=DEFAULT_CONFIG)
    parser.add_argument("--out", type=Path, required=True)
    parser.add_argument("--max-conditions", type=int)
    parser.add_argument("--replications", type=int)
    args = parser.parse_args()
    for limit in (args.max_conditions, args.replications):
        if limit is not None and limit < 1:
            parser.error("Condition and replication limits must be positive.")
    cells, metrics = compute(args.config.resolve(), args.max_conditions, args.replications)
    args.out.mkdir(parents=True, exist_ok=True)
    for name, data in (("cells.json", cells), ("metrics.json", metrics)):
        (args.out / name).write_text(
            json.dumps(data, indent=2, allow_nan=False) + "\n", encoding="utf-8"
        )


if __name__ == "__main__":
    main()

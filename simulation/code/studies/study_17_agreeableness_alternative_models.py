"""Refit alternative agreeableness measurement models and simulate their risks."""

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


def load(name, path):
    spec = importlib.util.spec_from_file_location(name, path.resolve())
    module = importlib.util.module_from_spec(spec)
    sys.modules[name] = module
    spec.loader.exec_module(module)
    return module


def read(path):
    return json.loads(path.read_text(encoding="utf-8"))


def write(path, payload):
    path.write_text(json.dumps(payload, indent=2, allow_nan=False) + "\n", encoding="utf-8")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--config", type=Path, default=CODE / "configs/agreeableness_alternative_models.json")
    parser.add_argument("--out", type=Path, required=True)
    parser.add_argument("--start-condition", type=int, default=0)
    parser.add_argument("--max-conditions", type=int)
    parser.add_argument("--start-replication", type=int, default=0)
    parser.add_argument("--replications", type=int)
    parser.add_argument("--rscript", default="Rscript")
    parser.add_argument("--fit-only", action="store_true")
    parser.add_argument("--fit-results", type=Path)
    parser.add_argument("--smoke", action="store_true")
    args = parser.parse_args()
    config = read(args.config)
    designs = read(args.config.parent / config["grid"])
    phase = "smoke" if args.smoke else "formal"
    start = args.start_replication
    count = config["replications"] if args.replications is None else args.replications
    stop = start + count
    if not 0 <= args.start_condition < len(designs) or (args.max_conditions is not None and args.max_conditions < 1):
        parser.error("Invalid condition range.")
    if start < 0 or count < 1 or stop > config["replications"]:
        parser.error("Invalid replication range.")
    if args.fit_only and args.fit_results is not None:
        parser.error("Choose either a new fit or an existing fit directory.")

    args.out.mkdir(parents=True, exist_ok=True)
    fits = args.fit_results or args.out
    if args.fit_results is None:
        subprocess.run([
            args.rscript, "--vanilla", str(CODE / "R/agreeableness_alternative_models.R"),
            str(REPO / "reproduction"), str(fits.resolve()), phase, str(CODE / "R/invariance_models"),
        ], check=True)
    app = load("_agreeableness_app", REPO / "ordinvrisk-app/ordinvrisk/__init__.py")
    algorithms = CODE / "studies/agreeableness"
    risk = load("_agreeableness_risk", algorithms / "risk.py")
    mc = load("_agreeableness_mc", algorithms / "mc.py")
    if risk.rows(fits / "gate.csv")[0]["mapping_passed"] != "TRUE":
        raise ValueError("Fitted parameters failed their mapping checks.")
    cases = risk.scenarios(fits)
    risks = {name: risk.risk(app, scenario) for name, scenario in cases.items()}
    passed, paths = risk.check_paths(app, cases, risks)
    write(args.out / "section_3_3.json", {"matches": passed, **paths})
    if not passed or risks["D"]["r"] != risks["D"]["f"]:
        raise ValueError("Scenario risk paths failed their consistency checks.")
    write(args.out / "scenario_parameters.json", {"nr": risk.NR, "nf": risk.NF, "scenarios": cases})
    write(args.out / "analytic.json", risks)
    if args.fit_only:
        return

    max_conditions = args.max_conditions or len(designs)
    diagnostic_count = config["smoke_diagnostic_replications" if args.smoke else "diagnostic_replications"]
    finished = []
    for kind in designs[args.start_condition:args.start_condition + max_conditions]:
        if (kind == "BC" and "B" not in cases) or (kind == "Bpsi" and kind not in cases):
            raise ValueError(f"Measurement model unavailable for {kind}.")
        block_size = config["block_replications"]
        for first in range(start, stop, block_size):
            request = {"phase": phase, "kind": kind, "start": first, "stop": min(first + block_size, stop),
                       "diagnostic_R": diagnostic_count}
            result = mc.simulation(app, risk, cases, request)
            write(args.out / f"{kind}_{first:06d}.request.json", request)
            write(args.out / f"{kind}_{first:06d}.result.json", result)
            finished.append((request, result))
    if start == 0 and args.start_condition == 0 and max_conditions >= len(designs):
        write(args.out / "mc_counts.json", mc.summarize(app, risk, cases, risks, finished, diagnostic_count, count))


if __name__ == "__main__":
    main()

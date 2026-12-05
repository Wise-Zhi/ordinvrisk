"""Compare first- and second-order delta and parameter-sampling intervals."""

import argparse
import csv
import gzip
import importlib.util
import json
import os
from pathlib import Path
import subprocess

for variable in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS",
                 "NUMEXPR_NUM_THREADS", "BLIS_NUM_THREADS"):
    os.environ[variable] = "1"

import numpy as np

CODE = Path(__file__).resolve().parents[1]
METHODS = CODE / "studies/interval_comparison"


def load(path, name):
    spec = importlib.util.spec_from_file_location(name, path.resolve())
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


def read(path):
    if path.suffix == ".gz":
        with gzip.open(path, "rt", encoding="utf-8") as source:
            return json.load(source)
    return json.loads(path.read_text(encoding="utf-8"))


def normal_rng(seed, groups, condition, rep):
    child = np.random.SeedSequence(seed).spawn(groups)[condition].spawn(500)[rep]
    return np.random.Generator(np.random.PCG64(child))


def write_lavaan_inputs(generator, config, condition, reps, output):
    k = condition["k"]
    data_bin = output / "ordinal.bin"
    z_bin = output / "draws.bin"
    tsv = output / "inputs.tsv"
    fields = ("k", "r", "nr", "nf", "syntax_type", "p_act", "M_ps", "run_d2", "run_ps",
              "run_hessian_check", "smoke", "data_bin", "z_bin")
    with (data_bin.open("wb") as data, z_bin.open("wb") as normals,
          tsv.open("w", encoding="utf-8", newline="") as sheet):
        writer = csv.DictWriter(sheet, fields, delimiter="\t", lineterminator="\n")
        writer.writeheader()
        for rep in reps:
            rng = normal_rng(config["seeds"]["formal_L_data"], 8, k, rep)
            nr, nf = condition["nr"], condition["nf"]
            truth = condition["truth"]
            if truth == "partial":
                groups = config["partial_parameters"]
                params_r = {"lambda": groups["r"]["lambda"], "tau": groups["r"]["tau"],
                            "theta_f": groups["r"]["theta"], "alpha": 0.0, "psi": groups["r"]["psi"]}
                params_f = {"lambda": groups["f"]["lambda"], "tau": groups["f"]["tau"],
                            "theta_f": groups["f"]["theta"], "alpha": groups["f"]["alpha"], "psi": groups["f"]["psi"]}
            else:
                params_r = params_f = config["parameters"][truth]
            ref = generator.draw(params_r, rng, nr, False)
            foc = generator.draw(params_f, rng, nf, True)
            data.write(np.vstack([ref, foc]).astype("<i4").tobytes(order="F"))
            rng = normal_rng(config["seeds"]["formal_PS"], 14, k, rep)
            p_act, draws = condition["p_act"], config["ps_M"]
            normals.write(rng.standard_normal((draws, p_act)).astype("<f8").tobytes(order="F"))
            writer.writerow(dict(k=k, r=rep, nr=nr, nf=nf, syntax_type=condition["syntax_type"],
                                 p_act=p_act, M_ps=draws, run_d2="TRUE", run_ps="TRUE",
                                 run_hessian_check="FALSE", smoke="FALSE",
                                 data_bin=data_bin.as_posix(), z_bin=z_bin.as_posix()))
    return tsv


def run_lavaan(args, config, condition, reps, output, generator):
    tsv = write_lavaan_inputs(generator, config, condition, reps, output)
    result = output / "lavaan.json"
    command = [args.rscript, "--vanilla", str(CODE / "R/interval_comparison.R"),
               str(tsv), str(result), str(CODE / "R/interval_partial.lav"),
               "cpp" if args.risk_backend == "cpp" else "r"]
    if args.risk_backend == "cpp":
        command.extend([str(args.r_library.resolve()), args.r_library_sha or ""])
    subprocess.run(command, check=True)
    payload = read(result)
    return payload["results"], {"risk_backend": payload["risk_backend"],
                                "library": payload["loaded_dll_path"]}


def run_likelihood(args, config, condition, reps, checkpoints):
    methods = load(METHODS / "likelihood_intervals.py", "_interval_likelihood")
    estimation = load(METHODS / "likelihood/estimation.py", "_interval_estimation")
    generator = load(METHODS / "likelihood/generator.py", "_interval_generator")
    numerical = load(METHODS / "risk/numerical.py", "_interval_numerical")
    lib, metadata = None, {"risk_backend": "python"}
    if args.risk_backend == "cpp":
        lib, metadata = methods.load_cpp_dll(args.c_library, args.c_library_sha)
        metadata["risk_backend"] = "cpp"
    k = condition["k"]
    records = []
    for rep in reps:
        cell = dict(k=k, r=rep, smoke=False, run_d2=True, run_ps=True,
                    run_hessian_check=False, M_ps=config["ps_M"])
        records.append(methods.run_one_m(cell, estimation, generator, numerical, lib,
                                         config["parameters"], checkpoints[f"{k - 8}:{rep}"], config))
    return records, metadata


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--config", type=Path, default=CODE / "configs/interval_comparison.json")
    parser.add_argument("--out", type=Path, required=True)
    parser.add_argument("--start-condition", type=int, default=0)
    parser.add_argument("--max-conditions", type=int, default=8)
    parser.add_argument("--start-replication", type=int, default=0)
    parser.add_argument("--replications", type=int)
    parser.add_argument("--rscript", default="Rscript")
    parser.add_argument("--risk-backend", choices=("python", "cpp"), default="python")
    parser.add_argument("--r-library", type=Path)
    parser.add_argument("--c-library", type=Path)
    parser.add_argument("--r-library-sha")
    parser.add_argument("--c-library-sha")
    parser.add_argument("--likelihood-inputs", type=Path, help="JSON mapping source condition:rep to fitting checkpoints")
    args = parser.parse_args()
    config = read(args.config)
    grid = read(args.config.parent / config["grid"])
    config["conditions"] = grid
    maximum = config["formal_replications_per_condition"]
    stop = maximum if args.replications is None else args.start_replication + args.replications
    if not 0 <= args.start_replication < stop <= maximum:
        parser.error("Invalid replication range.")
    if not 0 <= args.start_condition < len(grid) or args.max_conditions < 1:
        parser.error("Invalid condition range.")
    conditions = grid[args.start_condition:args.start_condition + args.max_conditions]
    parts = {row["part"] for row in conditions}
    if args.risk_backend == "cpp" and (("L" in parts and args.r_library is None) or
                                       ("M" in parts and args.c_library is None)):
        parser.error("Provide a shared library for each selected interface.")
    if "M" in parts and args.likelihood_inputs is None:
        parser.error("Likelihood conditions require --likelihood-inputs.")
    reps = range(args.start_replication, stop)
    checkpoints = read(args.likelihood_inputs) if "M" in parts else {}
    for row in conditions:
        if row["part"] == "M":
            missing = [rep for rep in reps if f"{row['k'] - 8}:{rep}" not in checkpoints]
            if missing:
                parser.error(f"Missing likelihood checkpoints for condition {row['k']}: {missing}")
    output = args.out.resolve()
    output.mkdir(parents=True, exist_ok=True)
    if any(output.iterdir()):
        parser.error("Choose an empty output directory.")
    generator = load(METHODS / "generator.py", "_interval_ordinal_generator")
    core = load(METHODS / "core_intervals.py", "_interval_core")
    by_condition, backends = {}, {}
    for row in conditions:
        directory = output / f"condition_{row['k']:02d}"
        directory.mkdir()
        if row["part"] == "L":
            records, metadata = run_lavaan(args, config, row, reps, directory, generator)
        else:
            records, metadata = run_likelihood(args, config, row, reps, checkpoints)
        by_condition[row["k"]] = records
        backends[row["k"]] = metadata
        core.atomic_write_json(directory / "records.json", records)
    core.atomic_write_json(output / "backends.json", backends)
    if len(reps) == maximum:
        aggregate = load(METHODS / "aggregate.py", "_interval_aggregate")
        truths = {row["k"]: config["truths"][str(row["k"])] for row in conditions}
        summary = aggregate.aggregate_formal(by_condition, truths, config | {"conditions": conditions})
        core.atomic_write_json(output / "summary.json", summary)


if __name__ == "__main__":
    main()

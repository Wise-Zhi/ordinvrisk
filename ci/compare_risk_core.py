"""Exercise both compiled interfaces at fixed equal-measurement risk inputs."""

import argparse
import csv
import ctypes
import importlib.util
import json
import math
from pathlib import Path
import subprocess
import sys

import numpy as np
from scipy.special import logit


CI = Path(__file__).resolve().parent
CODE = CI.parent / "simulation/code"
INTERVALS = CODE / "studies/interval_comparison"
FIXED_POINTS = [("balanced", 100, 100), ("smaller_focal", 100, 50),
                ("smaller_reference", 50, 100)]


def load(path, name):
    spec = importlib.util.spec_from_file_location(name, path)
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


def comparison(reference, compiled):
    if not math.isfinite(reference) or not math.isfinite(compiled):
        return {"reference": reference if math.isfinite(reference) else None,
                "compiled": compiled if math.isfinite(compiled) else None, "passed": False}
    risk_diff = abs(reference - compiled)
    logit_diff = None
    interior = 1e-12 <= reference <= 1 - 1e-12
    if interior and 0 < compiled < 1:
        logit_diff = abs(float(logit(reference)) - float(logit(compiled)))
    return {"reference": reference, "compiled": compiled, "risk_abs_diff": risk_diff,
            "logit_abs_diff": logit_diff,
            "passed": risk_diff <= 1e-12 and (not interior or
                       (logit_diff is not None and logit_diff <= 1e-9))}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--build-dir", type=Path, required=True)
    parser.add_argument("--out", type=Path, required=True)
    args = parser.parse_args()
    args.out.parent.mkdir(parents=True, exist_ok=True)
    suffix = ".dll" if sys.platform == "win32" else ".dylib" if sys.platform == "darwin" else ".so"
    c_path = (args.build_dir / ("ordinvrisk_core_c" + suffix)).resolve(strict=True)
    r_path = (args.build_dir / ("ordinvrisk_core_r" + (".dll" if sys.platform == "win32" else ".so"))).resolve(strict=True)

    methods = load(INTERVALS / "likelihood_intervals.py", "ci_likelihood_intervals")
    reference = load(INTERVALS / "risk/risk.py", "ci_risk_reference")
    lib, c_info = methods.load_cpp_dll(c_path)
    document = json.loads((CI.parent / "ordinvrisk-app/examples/parameters.json").read_text(encoding="utf-8"))
    params = document["params"]
    arrays = [np.ascontiguousarray(params[key], dtype=np.float64)
              for key in ("lambda", "tau", "theta_r", "theta_f")]
    lam, tau, tr, tf = arrays
    pointers = [array.ctypes.data_as(ctypes.POINTER(ctypes.c_double)) for array in arrays]
    p_lam, p_tau, p_tr, p_tf = pointers
    lookup = {point: (nr, nf) for point, nr, nf in FIXED_POINTS}

    input_path = args.out.with_name("risk_core_inputs.csv")
    with input_path.open("w", encoding="utf-8", newline="") as stream:
        writer = csv.writer(stream)
        writer.writerow(["point", "nr", "nf", "lambda", "theta_r", "theta_f",
                         *(f"threshold_{i}" for i in range(tau.shape[1]))])
        for point, nr, nf in FIXED_POINTS:
            writer.writerows((point, nr, nf, a, b, c, *row)
                             for a, b, c, row in zip(lam, tr, tf, tau, strict=True))

    rows = {point: {} for point, _, _ in FIXED_POINTS}
    for point, nr, nf in FIXED_POINTS:
        ref = reference.evaluate_arrays(*arrays, nr, nf, params["alpha"])["corrected"]
        out = ctypes.c_double()
        status = lib.ordinvrisk_eval_corrected(len(lam), tau.shape[1], p_lam, p_tau,
                                               p_tr, p_lam, p_tau, p_tf, 1.0, nr, nf,
                                               0, ctypes.byref(out))
        result = comparison(ref, out.value) if status == 0 else {"passed": False}
        rows[point]["python"] = {**result, "status": status}

    r_output = args.out.with_name("risk_core_r.csv")
    proc = subprocess.run(["Rscript", "--vanilla", str(CI / "compare_risk_core.R"), str(input_path),
                           str(r_path), str(r_output)], check=False)
    if proc.returncode == 0:
        with r_output.open(encoding="utf-8", newline="") as stream:
            records = list(csv.DictReader(stream))
        if [row["point"] for row in records] != list(lookup):
            raise ValueError("R returned a different set or order of fixed points")
        for row in records:
            status = int(row["status"])
            result = comparison(float(row["reference"]), float(row["compiled"])) if status == 0 else {"passed": False}
            rows[row["point"]]["r"] = {**result, "status": status}
    passed = proc.returncode == 0 and all(
        result[side]["passed"] for result in rows.values() for side in ("python", "r"))
    result = {"passed": passed, "absolute_risk_tolerance": 1e-12,
              "absolute_logit_tolerance": 1e-9, "python_library": c_info,
              "r_library": str(r_path), "r_exit_code": proc.returncode, "points": rows}
    args.out.write_text(json.dumps(result, indent=2, allow_nan=False) + "\n", encoding="utf-8")
    return 0 if passed else 1


if __name__ == "__main__":
    raise SystemExit(main())

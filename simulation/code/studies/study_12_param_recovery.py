from __future__ import annotations

import argparse
import json
import os
import sys
import time
from pathlib import Path

for _env_key in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "NUMEXPR_NUM_THREADS", "VECLIB_MAXIMUM_THREADS"):
    os.environ.setdefault(_env_key, "1")

CODE_DIR = Path(__file__).resolve().parents[1]
if str(CODE_DIR) not in sys.path:
    sys.path.insert(0, str(CODE_DIR))

import numpy as np
from ordinvrisk_sim import (
    estimation_general as est,
    generator,
    numerical_general as num,
    recovery_support,
    seeds as seed_mod,
)


def run_one_replication(shape_row: dict, rep: int, cfg: dict, n_starts: int) -> dict:
    J, C, nr, nf = shape_row["J"], shape_row["C"], shape_row["nr"], shape_row["nf"]
    truth = recovery_support.parameters(J, C)
    ss = seed_mod.recovery_seed(cfg["seed_root"], shape_row["shape"], rep,
                                cfg["total_shapes_in_design"], cfg["replications_per_shape"])
    rng = np.random.Generator(np.random.PCG64(ss))
    data = [generator.draw(truth, rng, nr, False), generator.draw(truth, rng, nf, True)]
    est.configure(J, C)
    runs = [est.fit_start(data, "M1", i) for i in range(n_starts)]
    diag = est.diagnose(data, "M1", runs)
    out = {
        "shape": shape_row["shape"], "J": J, "C": C, "nr": nr, "nf": nf, "replication": rep,
        "convergence": diag["convergence"], "usable": diag["usable"],
        "ll": diag["best"]["ll"] if "best" in diag else None,
        "x": diag["best"]["x"] if "best" in diag else None,
        "nodes": diag["best"]["nodes"] if "best" in diag else None,
        # Physical order: loadings, item-major thresholds, focal residual variances, alpha, psi.
        "parameter_standard_errors": diag.get("SE"),
        # Transformed order matches x above.
        "transformed_standard_errors": diag.get("transformed_SE"),
    }
    if diag["usable"]:
        delta_res = num.delta(diag, nr, nf)
        truth_risk = num.values(truth, nr, nf)["corrected"]
        out["corrected_risk_truth"] = truth_risk
        out["corrected_risk_point"] = delta_res["point"]["corrected"]
        out["corrected_risk_interval"] = delta_res.get("outputs", {}).get("corrected", {}).get("interval")
    return out


def main() -> int:
    parser = argparse.ArgumentParser(description="Study 12: General (J, C) parameter recovery.")
    parser.add_argument("--config", default=str(CODE_DIR / "configs/study_12_param_recovery.json"))
    parser.add_argument("--out", required=True)
    parser.add_argument("--max-shapes", type=int, default=None)
    parser.add_argument("--replications", type=int, default=None)
    parser.add_argument("--shape-ids", type=str, default=None, help="Comma-separated shape indices to run.")
    parser.add_argument("--rep-indices", type=str, default=None, help="Comma-separated replication indices (0-based).")
    parser.add_argument("--n-starts", type=int, default=None)
    args = parser.parse_args()
    t0 = time.perf_counter()
    cfg_path = Path(args.config).resolve()
    cfg = json.loads(cfg_path.read_text(encoding="utf-8"))
    out_dir = Path(args.out).resolve()
    out_dir.mkdir(parents=True, exist_ok=True)
    shapes = json.loads((cfg_path.parent / cfg["shapes_file"]).read_text(encoding="utf-8"))
    if args.shape_ids is not None:
        wanted = {int(x) for x in args.shape_ids.split(",")}
        available = {s["shape"] for s in shapes}
        missing = sorted(wanted - available)
        if missing:
            raise ValueError(f"Unknown --shape-ids not present in {cfg['shapes_file']}: {missing}")
        shapes = [s for s in shapes if s["shape"] in wanted]
    elif args.max_shapes is not None:
        shapes = shapes[:args.max_shapes]
    if args.rep_indices is not None:
        reps = [int(x) for x in args.rep_indices.split(",")]
    else:
        n_r = cfg["replications_per_shape"] if args.replications is None else args.replications
        reps = list(range(n_r))
    n_starts = cfg["n_starts"] if args.n_starts is None else args.n_starts
    rows = [run_one_replication(s, r, cfg, n_starts) for s in shapes for r in reps]
    summary = {"study": cfg["study"], "replications_run": len(rows), "wall_seconds": time.perf_counter() - t0}
    (out_dir / "study_12_output.json").write_text(
        json.dumps({"summary": summary, "rows": rows}, indent=2) + "\n", encoding="utf-8")
    print(json.dumps(summary))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())

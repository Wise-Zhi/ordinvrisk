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
from ordinvrisk_sim import core, science, seeds as seed_mod


def run(config: dict, config_dir: Path, out_dir: Path, max_conditions: int | None = None,
        mc_reps: int | None = None) -> dict:
    t0 = time.perf_counter()
    out_dir.mkdir(parents=True, exist_ok=True)
    result: dict = {"study": config["study"]}

    # Binary worst-case grid
    r_lo, r_hi, r_n, _ = config["binary_ratio_grid"]
    sf_lo, sf_hi, sf_n, _ = config["binary_sf_grid"]
    ratios = np.geomspace(r_lo, r_hi, r_n)
    sfs = np.linspace(sf_lo, sf_hi, sf_n)
    binary_rows = []
    for ratio in ratios:
        if abs(ratio - 1.0) <= 1e-3:
            continue
        for sf in sfs:
            binary_rows.append(science.binary_optimum(float(ratio * sf), float(sf)))
    result["binary_count"] = len(binary_rows)

    # Multicategory feasible lower bounds
    mc_multi = []
    if config.get("run_multicategory", True):
        for c_val in config["multicategory_C"]:
            for pi_min in config["multicategory_pi_min"]:
                for ratio in config["multicategory_ratios"]:
                    mc_multi.append(science.multicategory(
                        c_val, pi_min, ratio,
                        starts=config["multicategory_starts"],
                        seed=config["multicategory_seed"],
                    ))
    result["multicategory_count"] = len(mc_multi)

    # dMACS correlation grid
    dmacs_rows = []
    if config.get("run_dmacs_grid", True):
        grid_worst = science.worst_case_grid()
        if max_conditions is not None:
            grid_worst = grid_worst[:max_conditions]
        for cond in grid_worst:
            dmacs_rows.append(science.worst_case_condition(core, cond))
    result["dmacs_count"] = len(dmacs_rows)

    # Sealed MC conditions
    mc_rows = []
    if config.get("run_mc", True):
        grid = json.loads((config_dir / config["mc_grid"]).read_text(encoding="utf-8"))
        if max_conditions is not None:
            grid = grid[:max_conditions]
        n_total = config["mc_n_conditions"]
        r_total = config["mc_replications"]
        r_run = r_total if mc_reps is None else mc_reps
        for entry in grid:
            cond = entry["condition"]
            ana = core.analytic(cond)
            ss = seed_mod.two_level_spawn(config["mc_seed"], n_total, entry["ordinal"], r_total, 0, r_run)
            counts = core.mc(cond, ss)
            comp_w = core.compare(ana["rates"]["Welch"], counts["Welch"], counts["R"])
            mc_rows.append({"ordinal": entry["ordinal"], "full_grid_id": entry["full_grid_id"],
                            "analytic": ana, "counts": counts, "comparison_welch": comp_w})
    result["mc_count"] = len(mc_rows)
    result["wall_seconds"] = time.perf_counter() - t0
    payload = {"summary": result, "binary": binary_rows, "multicategory": mc_multi,
               "dmacs": dmacs_rows, "mc": mc_rows}
    (out_dir / "study_01_output.json").write_text(json.dumps(payload, indent=2) + "\n", encoding="utf-8")
    return result


def main() -> int:
    parser = argparse.ArgumentParser(description="Study 01: Worst-case thresholds, dMACS, and MC.")
    parser.add_argument("--config", default=str(CODE_DIR / "configs/study_01_worst_case.json"))
    parser.add_argument("--out", required=True)
    parser.add_argument("--max-conditions", type=int, default=None)
    parser.add_argument("--replications", type=int, default=None)
    args = parser.parse_args()
    cfg_path = Path(args.config).resolve()
    cfg = json.loads(cfg_path.read_text(encoding="utf-8"))
    res = run(cfg, cfg_path.parent, Path(args.out).resolve(), args.max_conditions, args.replications)
    print(json.dumps(res))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())

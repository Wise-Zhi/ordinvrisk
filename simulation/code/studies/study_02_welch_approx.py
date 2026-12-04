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

from ordinvrisk_sim import core, corrected, cumulants, seeds as seed_mod


def run_grid_block(spec: dict, config_dir: Path, max_conditions: int | None, mc_reps: int | None) -> list[dict]:
    grid = json.loads((config_dir / spec["grid"]).read_text(encoding="utf-8"))
    if max_conditions is not None:
        grid = grid[:max_conditions]
    n_total = spec["n_conditions"]
    r_total = spec["replications"]
    r_run = r_total if mc_reps is None else mc_reps
    rows = []
    for entry in grid:
        cond = entry["condition"]
        ana = corrected.analytic(core, cumulants, cond)
        ss = seed_mod.two_level_spawn(spec["seed"], n_total, entry["ordinal"], r_total, 0, r_run)
        counts = core.mc(cond, ss)
        comp_orig = core.compare(ana["original"]["rates"]["Welch"], counts["Welch"], counts["R"])
        comp_corr = core.compare(ana["corrected"]["rate"], counts["Welch"], counts["R"])
        rows.append({
            "ordinal": entry["ordinal"],
            "full_grid_id": entry["full_grid_id"],
            "analytic": ana,
            "counts": counts,
            "comparison_original": comp_orig,
            "comparison_corrected": comp_corr,
        })
        core._rate.PATHS.clear()
    return rows


def main() -> int:
    parser = argparse.ArgumentParser(description="Study 02: Welch original and skewness-corrected approximations.")
    parser.add_argument("--config", default=str(CODE_DIR / "configs/study_02_welch_approx.json"))
    parser.add_argument("--out", required=True)
    parser.add_argument("--max-conditions", type=int, default=None)
    parser.add_argument("--replications", type=int, default=None)
    args = parser.parse_args()
    t0 = time.perf_counter()
    cfg_path = Path(args.config).resolve()
    cfg = json.loads(cfg_path.read_text(encoding="utf-8"))
    out_dir = Path(args.out).resolve()
    out_dir.mkdir(parents=True, exist_ok=True)
    eq_rows = run_grid_block(cfg["equal_groups"], cfg_path.parent, args.max_conditions, args.replications)
    full_rows = run_grid_block(cfg["full_design"], cfg_path.parent, args.max_conditions, args.replications)
    summary = {
        "study": cfg["study"],
        "equal_groups_count": len(eq_rows),
        "full_design_count": len(full_rows),
        "wall_seconds": time.perf_counter() - t0,
    }
    (out_dir / "study_02_output.json").write_text(
        json.dumps({"summary": summary, "equal_groups": eq_rows, "full_design": full_rows}, indent=2) + "\n",
        encoding="utf-8",
    )
    print(json.dumps(summary))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())

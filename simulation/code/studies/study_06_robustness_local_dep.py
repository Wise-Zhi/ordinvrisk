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

from ordinvrisk_sim import core, corrected, cumulants_dep, generator_dep, seeds as seed_mod


def main() -> int:
    parser = argparse.ArgumentParser(description="Study 06: Robustness to local dependence.")
    parser.add_argument("--config", default=str(CODE_DIR / "configs/study_06_robustness_local_dep.json"))
    parser.add_argument("--out", required=True)
    parser.add_argument("--max-conditions", type=int, default=None)
    parser.add_argument("--replications", type=int, default=None)
    args = parser.parse_args()
    t0 = time.perf_counter()
    cfg_path = Path(args.config).resolve()
    cfg = json.loads(cfg_path.read_text(encoding="utf-8"))
    out_dir = Path(args.out).resolve()
    out_dir.mkdir(parents=True, exist_ok=True)
    grid = json.loads((cfg_path.parent / cfg["grid"]).read_text(encoding="utf-8"))
    if args.max_conditions is not None:
        grid = grid[:args.max_conditions]
    r_total = cfg["replications"]
    r_run = r_total if args.replications is None else args.replications
    rows = []
    for entry in grid:
        cond = entry["condition"]
        nr, nf = cond["nr"], round(cond["nr"] * cond["ratio"])
        ss = seed_mod.explicit_two_level(cfg["seed"], entry["ordinal"], 0, r_run)
        per_rho = {}
        for rho in cfg["rhos"]:
            mom = cumulants_dep.condition(core, cond, rho)
            corr = corrected.tails(core, mom["r"]["mean"], mom["r"]["variance"], mom["r"]["k3"],
                                   mom["f"]["mean"], mom["f"]["variance"], mom["f"]["k3"], nr, nf)
            counts = generator_dep.mc(core, cond, ss, rho)
            comp = core.compare(corr["rate"], counts["Welch"], counts["R"])
            per_rho[str(rho)] = {"corrected_rate": corr["rate"], "counts": counts, "comparison": comp}
            core._rate.PATHS.clear()
        rows.append({"ordinal": entry["ordinal"], "full_grid_id": entry["full_grid_id"], "by_rho": per_rho})
    summary = {"study": cfg["study"], "conditions": len(rows), "wall_seconds": time.perf_counter() - t0}
    (out_dir / "study_06_output.json").write_text(
        json.dumps({"summary": summary, "rows": rows}, indent=2) + "\n", encoding="utf-8")
    print(json.dumps(summary))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())

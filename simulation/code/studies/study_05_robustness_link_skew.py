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

from ordinvrisk_sim import core, corrected, cumulants_general, generator_general, seeds as seed_mod


def main() -> int:
    parser = argparse.ArgumentParser(description="Study 05: Robustness to logit link and skewed latent.")
    parser.add_argument("--config", default=str(CODE_DIR / "configs/study_05_robustness_link_skew.json"))
    parser.add_argument("--out", required=True)
    parser.add_argument("--max-conditions", type=int, default=None)
    parser.add_argument("--replications", type=int, default=None)
    args = parser.parse_args()
    t0 = time.perf_counter()
    cfg_path = Path(args.config).resolve()
    cfg = json.loads(cfg_path.read_text(encoding="utf-8"))
    out_dir = Path(args.out).resolve()
    out_dir.mkdir(parents=True, exist_ok=True)
    r_total = cfg["replications"]
    r_run = r_total if args.replications is None else args.replications
    by_model = {}
    for model in cfg["models"]:
        grid = json.loads((cfg_path.parent / cfg["grids"][model]).read_text(encoding="utf-8"))
        if args.max_conditions is not None:
            grid = grid[:args.max_conditions]
        entropy = cfg["seeds"][model]
        rows = []
        for entry in grid:
            cond = entry["condition"]
            nr, nf = cond["nr"], round(cond["nr"] * cond["ratio"])
            mom = cumulants_general.condition(core, cond, model)
            corr = corrected.tails(core, mom["r"]["mean"], mom["r"]["variance"], mom["r"]["k3"],
                                   mom["f"]["mean"], mom["f"]["variance"], mom["f"]["k3"], nr, nf)
            ss = seed_mod.explicit_two_level(entropy, entry["ordinal"], 0, r_run)
            counts = generator_general.mc(core, cond, ss, model)
            comp = core.compare(corr["rate"], counts["Welch"], counts["R"])
            rows.append({"ordinal": entry["ordinal"], "full_grid_id": entry["full_grid_id"],
                         "corrected_rate": corr["rate"], "counts": counts, "comparison": comp})
            core._rate.PATHS.clear()
        by_model[model] = rows
    summary = {"study": cfg["study"], "counts_per_model": {k: len(v) for k, v in by_model.items()},
               "wall_seconds": time.perf_counter() - t0}
    (out_dir / "study_05_output.json").write_text(
        json.dumps({"summary": summary, "models": by_model}, indent=2) + "\n", encoding="utf-8")
    print(json.dumps(summary))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())

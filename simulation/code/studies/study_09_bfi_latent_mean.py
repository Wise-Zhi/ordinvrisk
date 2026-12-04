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
from ordinvrisk_sim import bfi_data, constrained, estimation_bfi as est, statistics


def main() -> int:
    parser = argparse.ArgumentParser(description="Study 09: bfi latent mean comparison (constrained alpha=0).")
    parser.add_argument("--config", default=str(CODE_DIR / "configs/study_09_bfi_latent_mean.json"))
    parser.add_argument("--data-dir", required=True)
    parser.add_argument("--out", required=True)
    parser.add_argument("--max-conditions", type=int, default=None)
    parser.add_argument("--n-starts", type=int, default=None)
    args = parser.parse_args()
    t0 = time.perf_counter()
    cfg = json.loads(Path(args.config).resolve().read_text(encoding="utf-8"))
    out_dir = Path(args.out).resolve()
    out_dir.mkdir(parents=True, exist_ok=True)
    scales = cfg["scales"][:args.max_conditions] if args.max_conditions else cfg["scales"]
    n_starts = cfg["random_starts"] if args.n_starts is None else args.n_starts
    rng = np.random.Generator(np.random.PCG64(cfg["random_seed"]))
    results = {}
    for scale in scales:
        data = bfi_data.load_bfi_scale(args.data_dir, scale)
        obs_diff = float(data[1].sum(axis=1).mean() - data[0].sum(axis=1).mean())
        scale_res = {}
        for model in cfg["models"]:
            free_runs = [est.fit_start(data, model, i) for i in range(n_starts)]
            free_diag = est.diagnose(data, model, free_runs)
            starts_c = constrained.random_starts(data, model, rng)[:n_starts]
            starts_c.append(np.asarray(free_diag["best"]["x"])[:-1])
            con_runs = [constrained.fit_start(data, model, x0) for x0 in starts_c]
            con_diag = constrained.diagnose(data, model, con_runs)
            se_vec = free_diag.get("SE")
            alpha_se = se_vec[-2] if se_vec is not None else None
            stat = statistics.compute(
                free_diag["parameters"]["alpha"], alpha_se,
                free_diag["best"]["ll"], con_diag["best"]["ll"], obs_diff,
                usable=bool(free_diag["usable"] and con_diag["usable"]),
                near_singular=bool(free_diag["near_singular"]),
            )
            scale_res[model] = stat
        results[scale] = scale_res
    summary = {"study": cfg["study"], "scales": scales, "wall_seconds": time.perf_counter() - t0}
    (out_dir / "study_09_output.json").write_text(
        json.dumps({"summary": summary, "scales": results}, indent=2) + "\n", encoding="utf-8")
    print(json.dumps(summary))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())

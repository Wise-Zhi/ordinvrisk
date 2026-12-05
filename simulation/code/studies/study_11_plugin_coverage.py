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

from ordinvrisk_sim import estimation_bfi as est, plugin_coverage


def main() -> int:
    parser = argparse.ArgumentParser(description="Study 11: Plug-in risk accuracy and 95% CI coverage.")
    parser.add_argument("--config", default=str(CODE_DIR / "configs/study_11_plugin_coverage.json"))
    parser.add_argument("--out", required=True)
    parser.add_argument("--max-conditions", type=int, default=None)
    parser.add_argument("--replications", type=int, default=None)
    parser.add_argument("--mc-blocks", type=int, default=None)
    parser.add_argument("--n-starts", type=int, default=None)
    parser.add_argument("--export-checkpoints", type=Path,
                        help="Write the likelihood fitting inputs for study 19 as JSON.")
    args = parser.parse_args()
    t0 = time.perf_counter()
    cfg_path = Path(args.config).resolve()
    cfg = json.loads(cfg_path.read_text(encoding="utf-8"))
    out_dir = Path(args.out).resolve()
    out_dir.mkdir(parents=True, exist_ok=True)
    cond_data = json.loads((cfg_path.parent / cfg["conditions_file"]).read_text(encoding="utf-8"))
    conds = cond_data["conditions"][:args.max_conditions] if args.max_conditions else cond_data["conditions"]
    n_reps = cfg["replications"] if args.replications is None else args.replications
    n_blocks = cfg["mc_blocks"] if args.mc_blocks is None else args.mc_blocks
    n_starts = cfg["n_starts"] if args.n_starts is None else args.n_starts
    rows = []
    checkpoints = {} if args.export_checkpoints is not None else None
    for cond in conds:
        cid = cond["id"]
        p = cond_data["parameters"][cond["truth"]]
        nr, nf = cond["n"]
        true_risk = plugin_coverage.raw_risk(p, nr, nf)["corrected"]
        mc_rej = 0
        mc_trials = 0
        for blk in range(n_blocks):
            m = plugin_coverage.mc_block(p, nr, nf, cfg["mc_root"], cid, blk,
                                         cfg["mc_block_size"], cfg["mc_draw_batch_size"])
            mc_rej += m["rejections"]
            mc_trials += m["trials"]
        rep_out = []
        for rep in range(n_reps):
            data = plugin_coverage.draw_dataset(p, nr, nf, cfg["replication_root"], cid, rep)
            runs = [est.fit_start(data, "M1", i) for i in range(n_starts)]
            if checkpoints is not None:
                checkpoints[f"{cid}:{rep}"] = {
                    "root": cfg["replication_root"], "spawn_key": [cid, rep], "fit_starts": runs
                }
            diag = est.diagnose(data, "M1", runs)
            est_res = plugin_coverage.estimate(diag, nr, nf) if diag["usable"] else None
            rep_out.append({"rep": rep, "usable": diag["usable"],
                            "point": est_res["point"] if est_res else None,
                            "interval_a": est_res["a"]["interval"] if (est_res and est_res["a"]) else None,
                            "interval_b": est_res["b"]["interval"] if (est_res and est_res["b"]) else None})
        rows.append({"id": cid, "truth": cond["truth"], "n": [nr, nf], "true_risk": true_risk,
                     "mc_rejected": mc_rej, "mc_trials": mc_trials, "replications": rep_out})
    summary = {"study": cfg["study"], "conditions": len(rows), "wall_seconds": time.perf_counter() - t0}
    (out_dir / "study_11_output.json").write_text(
        json.dumps({"summary": summary, "rows": rows}, indent=2) + "\n", encoding="utf-8")
    print(json.dumps(summary))
    if checkpoints is not None:
        args.export_checkpoints.write_text(json.dumps(checkpoints, separators=(",", ":")),
                                           encoding="utf-8")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())

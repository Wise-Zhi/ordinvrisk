from __future__ import annotations

import argparse
import csv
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
from ordinvrisk_sim import bfi_data, estimation_bfi as est, generator, intervals, numerical_bfi as num, seeds as seed_mod


def main() -> int:
    parser = argparse.ArgumentParser(description="Study 08: bfi delta CIs and parametric bootstrap.")
    parser.add_argument("--config", default=str(CODE_DIR / "configs/study_08_bfi_uncertainty.json"))
    parser.add_argument("--data-dir", required=True)
    parser.add_argument("--out", required=True)
    parser.add_argument("--max-conditions", type=int, default=None)
    parser.add_argument("--replications", type=int, default=None)
    parser.add_argument("--n-starts", type=int, default=None)
    args = parser.parse_args()
    t0 = time.perf_counter()
    cfg = json.loads(Path(args.config).resolve().read_text(encoding="utf-8"))
    out_dir = Path(args.out).resolve()
    out_dir.mkdir(parents=True, exist_ok=True)
    scales = cfg["scales"][:args.max_conditions] if args.max_conditions else cfg["scales"]
    n_starts = cfg["n_starts"] if args.n_starts is None else args.n_starts
    b_total = cfg["bootstrap_replications"]
    b_run = b_total if args.replications is None else args.replications
    results = {}
    bootstrap_records = []
    for scale in scales:
        data = bfi_data.load_bfi_scale(args.data_dir, scale)
        nr, nf = len(data[0]), len(data[1])
        runs = [est.fit_start(data, "M1", i) for i in range(n_starts)]
        diag = est.diagnose(data, "M1", runs)
        delta_res = num.delta(diag, nr, nf)
        boot_rows = []
        if cfg.get("run_bootstrap", True) and b_run > 0:
            p = diag["parameters"]
            s_idx = bfi_data.SCALES.index(scale)
            for b in range(b_run):
                ss = seed_mod.bootstrap_seed(cfg["bootstrap_seed"], s_idx, b, len(bfi_data.SCALES), b_total)
                rng = np.random.Generator(np.random.PCG64(ss))
                b_data = [generator.draw(p, rng, nr, False), generator.draw(p, rng, nf, True)]
                b_runs = [est.fit_start(b_data, "M1", i) for i in range(n_starts)]
                b_diag = est.diagnose(b_data, "M1", b_runs)
                vals = num.values(b_diag["parameters"], nr, nf) if b_diag["usable"] else {k: None for k in num.KEYS}
                boot_rows.append({"index": b, "fit_usable": b_diag["usable"], "values": vals})
        bootstrap_records.extend(
            {"scale": scale, "index": row["index"], "fit_usable": row["fit_usable"], **row["values"]}
            for row in boot_rows
        )
        results[scale] = {
            "nr": nr, "nf": nf,
            "delta_label": delta_res["label"],
            "delta_outputs": {k: {"point": v["point"], "se": v["se"], "interval": v["interval"]}
                              for k, v in delta_res.get("outputs", {}).items()},
            "bootstrap_count": len(boot_rows),
            "bootstrap_summary": {
                k: intervals.summarize([r["values"][k] if r["fit_usable"] else None for r in boot_rows],
                                       risk=(k in intervals.KEYS[:3]), unsigned=(k == "D_u"))
                for k in intervals.KEYS
            } if boot_rows else None,
        }
    summary = {"study": cfg["study"], "scales": scales, "wall_seconds": time.perf_counter() - t0}
    (out_dir / "study_08_output.json").write_text(
        json.dumps({"summary": summary, "scales": results}, indent=2) + "\n", encoding="utf-8")
    with (out_dir / "study_08_bootstrap.csv").open("w", encoding="utf-8", newline="") as stream:
        writer = csv.DictWriter(stream, fieldnames=("scale", "index", "fit_usable", *num.KEYS))
        writer.writeheader()
        writer.writerows(bootstrap_records)
    print(json.dumps(summary))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())

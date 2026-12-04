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
    bfi_data, calibration, core, corrected, cumulants,
    estimation_bfi as est, generator, seeds as seed_mod, wrapper_psi,
)


def main() -> int:
    parser = argparse.ArgumentParser(description="Study 10: bfi free focal latent variance sensitivity.")
    parser.add_argument("--config", default=str(CODE_DIR / "configs/study_10_bfi_free_psi.json"))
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
    r_total = cfg["mc_replications"]
    r_run = r_total if args.replications is None else args.replications
    mods = {"core": core, "cumulants": cumulants, "corrected": corrected, "calibration": calibration}
    results = {}
    for scale in scales:
        data = bfi_data.load_bfi_scale(args.data_dir, scale)
        nr, nf = len(data[0]), len(data[1])
        runs = [est.fit_start(data, "M2", i) for i in range(n_starts)]
        diag = est.diagnose(data, "M2", runs)
        p = diag["parameters"]
        ana = wrapper_psi.risk(mods, p, nr, nf)
        ss = seed_mod.two_level_spawn(cfg["mc_seed"], len(bfi_data.SCALES), bfi_data.SCALES.index(scale), r_total, 0, r_run)
        p_null = dict(p, alpha=0.0)
        rej = 0
        for s in ss:
            rng = np.random.Generator(np.random.PCG64(s))
            r = generator.draw(p_null, rng, nr, False).sum(axis=1)[None, :]
            f = generator.draw(p_null, rng, nf, True).sum(axis=1)[None, :]
            rej += int(core.tests(r, f)["Welch"][0])
        results[scale] = {"nr": nr, "nf": nf, "psi": p["psi"], "analytic": ana, "mc": {"rejected": rej, "R": r_run}}
    summary = {"study": cfg["study"], "scales": scales, "wall_seconds": time.perf_counter() - t0}
    (out_dir / "study_10_output.json").write_text(
        json.dumps({"summary": summary, "scales": results}, indent=2) + "\n", encoding="utf-8")
    print(json.dumps(summary))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())

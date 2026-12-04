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
from scipy.special import stdtr
from ordinvrisk_sim import bfi_data, estimation_bfi as est, generator, risk, seeds as seed_mod


def welch_test(r, f):
    r, f = np.asarray(r, dtype=float), np.asarray(f, dtype=float)
    vr, vf = r.var(ddof=1) / len(r), f.var(ddof=1) / len(f)
    df = (vr + vf) ** 2 / (vr ** 2 / (len(r) - 1) + vf ** 2 / (len(f) - 1))
    t_stat = (f.mean() - r.mean()) / np.sqrt(vr + vf)
    return {"t": float(t_stat), "df": float(df), "p": float(2 * stdtr(df, -abs(t_stat))),
            "mean_r": float(r.mean()), "mean_f": float(f.mean())}


def run_mc(parameters, nr, nf, ss):
    p = dict(parameters, alpha=0.0, psi=1.0)
    rejected = 0
    for s in ss:
        rng = np.random.Generator(np.random.PCG64(s))
        r = generator.draw(p, rng, nr, False).sum(axis=1)
        f = generator.draw(p, rng, nf, True).sum(axis=1)
        rejected += int(welch_test(r, f)["p"] < 0.05)
    return {"rejected": rejected, "R": len(ss)}


def main() -> int:
    parser = argparse.ArgumentParser(description="Study 07: Empirical bfi M0/M1/M2 estimation and MC.")
    parser.add_argument("--config", default=str(CODE_DIR / "configs/study_07_bfi_empirical.json"))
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
    results = {}
    for scale in scales:
        data = bfi_data.load_bfi_scale(args.data_dir, scale)
        nr, nf = len(data[0]), len(data[1])
        fits = {}
        for model in cfg["models"]:
            runs = [est.fit_start(data, model, i) for i in range(n_starts)]
            fits[model] = est.diagnose(data, model, runs)
        m1_p = fits["M1"]["parameters"]
        metrics = risk.evaluate_arrays(m1_p["lambda"], m1_p["tau"], np.ones(5), m1_p["theta_f"], nr, nf, 0.0)
        ss = seed_mod.two_level_spawn(cfg["mc_seed"], len(bfi_data.SCALES), bfi_data.SCALES.index(scale), r_total, 0, r_run)
        mc_res = run_mc(m1_p, nr, nf, ss)
        results[scale] = {
            "nr": nr, "nf": nf,
            "observed_welch": welch_test(data[0].sum(axis=1), data[1].sum(axis=1)),
            "metrics": {k: metrics[k] for k in ("D_s", "D_u", "K", "original", "corrected", "D_tol")},
            "mc": mc_res,
            "loglikelihood": {m: fits[m]["best"]["ll"] for m in cfg["models"]},
        }
    summary = {"study": cfg["study"], "scales": scales, "wall_seconds": time.perf_counter() - t0}
    (out_dir / "study_07_output.json").write_text(
        json.dumps({"summary": summary, "scales": results}, indent=2) + "\n", encoding="utf-8")
    print(json.dumps(summary))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())

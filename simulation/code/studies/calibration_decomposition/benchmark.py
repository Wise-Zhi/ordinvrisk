"""Measure the unmodified, public ordinal-risk APIs in design order."""

from itertools import product
import math
from time import perf_counter, process_time

import numpy as np
from scipy.special import ndtri


DESIGNS = tuple(product((5, 10, 20, 40), (2, 5, 7), (100, 1000, 3000)))
SMOKE_DESIGN = (40, 7, 3000)
STOP_SECONDS = 4.5 * 3600
PROJECTION_LIMIT = 4 * 3600


def design_params(j, c):
    thresholds = (math.sqrt(2) * (ndtri(np.arange(1, c) / c) + .5)).tolist()
    return {
        "lambda": [1.] * j, "theta_r": [1.] * j, "theta_f": [1.5] * j,
        "tau": [thresholds.copy() for _ in range(j)], "alpha": 0.,
    }


def timing_summary(samples):
    summary = {"status": "measured", "measurements": len(samples)}
    for clock in ("wall", "cpu"):
        values = [sample[clock] for sample in samples]
        if len(values) == 10:
            q1, median, q3 = np.quantile(values, [.25, .5, .75])
            summary[clock] = {"median": float(median), "iqr": float(q3 - q1)}
        else:
            summary[clock] = {"min": min(values), "max": max(values)}
    return summary


def measure(call, notify, method, repetitions, clear):
    last_notify = perf_counter()
    context = {"stage": "warmup", "measurement": 0, "wall_overhead": 0., "cpu_overhead": 0.}

    def heartbeat(done, total):
        nonlocal last_notify
        now = perf_counter()
        if now - last_notify >= 55:
            cpu_start = process_time()
            notify(f"{method} {context['stage']} {context['measurement']}，MC {done}/{total}")
            context["cpu_overhead"] += process_time() - cpu_start
            last_notify = perf_counter()
            context["wall_overhead"] += last_notify - now

    notify(f"{method} warmup")
    warm_start = perf_counter()
    warm_output = call(heartbeat)
    warmup_seconds = perf_counter() - warm_start
    clear()
    samples = []
    output = warm_output
    for index in range(1, repetitions + 1):
        notify(f"{method} measurement {index}/{repetitions}")
        context.update(stage="measurement", measurement=index, wall_overhead=0., cpu_overhead=0.)
        last_notify = perf_counter()
        calls = 0
        cpu_start, wall_start = process_time(), perf_counter()
        while True:
            output = call(heartbeat)
            calls += 1
            wall = perf_counter() - wall_start - context["wall_overhead"]
            if wall > .2:
                cpu = process_time() - cpu_start - context["cpu_overhead"]
                break
        clear()
        samples.append({"wall": wall / calls, "cpu": max(0., cpu) / calls, "calls": calls})
    return {
        **timing_summary(samples), "samples": samples, "estimate": output,
        "warmup_wall_seconds": warmup_seconds,
    }


def one_design(api, design, *, smoke, mc10_repetitions, elapsed, progress, processes, checkpoint):
    j, c, n = design
    row = {"J": j, "C": c, "n": n, "status": "partial", "methods": {}}
    row["processes_before"] = processes()
    params = design_params(j, c)
    ref, focal = (api.total_score_moments(params, grp) for grp in ("r", "f"))
    delta = focal["mean"] - ref["mean"]
    ds = delta / math.sqrt((ref["variance"] + focal["variance"]) / 2)
    row.update(delta=delta, D_s=ds, k3_r=ref["k3"], k3_f=focal["k3"])
    checkpoint(row)
    if not all(math.isfinite(x) and x != 0 for x in (delta, ref["k3"], focal["k3"])):
        row["status"] = "moment check failed"
        checkpoint(row)
        return row

    def evaluate(_):
        return api.evaluate(params, n, n)

    def calibration(_):
        # The evaluate estimate is populated by its measured call before this method.
        return api.calibration_K(row["methods"]["evaluate"]["estimate"]["D_s"], n, n)

    def combined(_):
        return api.calibration_K(api.evaluate(params, n, n)["D_s"], n, n)

    def mc(repetitions):
        def call(heartbeat):
            seed = np.random.SeedSequence(20261142 if repetitions == 100000 else 20261138)
            return api.mc_check(params, n, n, repetitions, seed, heartbeat=heartbeat)
        return call

    def clear_diagnostics():
        # Public calls append frozen rate diagnostics. Release them outside the clocks.
        api.api.rate.PATHS.clear()

    short = 1 if smoke else 10
    specifications = [
        ("evaluate", evaluate, short),
        ("calibration_K", calibration, short),
        ("evaluate_plus_K", combined, short),
        ("mc_1000", mc(1000), short),
        ("mc_10000", mc(10000), 1 if smoke else mc10_repetitions),
    ]
    if not smoke:
        specifications.append(("mc_100000", mc(100000), 1))
    for method, call, count in specifications:
        if elapsed() >= STOP_SECONDS:
            break
        if method == "mc_100000":
            actual = row["methods"]["mc_10000"]["samples"]
            med = {clock: float(np.median([s[clock] for s in actual])) for clock in ("wall", "cpu")}
            if med["wall"] > 60:
                row["methods"][method] = {
                    "status": "extrapolated", "measurements": 0,
                    **{clock: 10 * value for clock, value in med.items()},
                }
                checkpoint(row)
                continue
        row["methods"][method] = measure(call, progress, method, count, clear_diagnostics)
        if method == "evaluate":
            row["D_s"] = row["methods"][method]["estimate"]["D_s"]
            row["moment_D_s"] = ds
        checkpoint(row)
    row["processes_after"] = processes()
    row["status"] = "complete" if len(row["methods"]) == len(specifications) else "deadline"
    checkpoint(row)
    return row


def project(smoke):
    samples = smoke["methods"]
    combined = samples["evaluate_plus_K"]["samples"][0]["wall"]
    mc1_worst = samples["mc_1000"]["samples"][0]["wall"]
    mc10_worst = samples["mc_10000"]["samples"][0]["wall"]

    def total(mc10_count):
        seconds = 0.
        for j, _, n in DESIGNS:
            scale = j * n / (SMOKE_DESIGN[0] * SMOKE_DESIGN[2])
            mc10 = mc10_worst * scale
            seconds += 10 * combined + 10 * mc1_worst * scale + mc10_count * mc10
            if mc10 <= 60:
                seconds += 10 * mc10
        return seconds

    seconds_3, seconds_1 = total(3), total(1)
    repetitions = 1 if seconds_3 > PROJECTION_LIMIT else 3
    return {
        "with_three_seconds": seconds_3, "with_one_seconds": seconds_1,
        "mc10000_repetitions": repetitions,
        "allowed": (seconds_1 if repetitions == 1 else seconds_3) <= PROJECTION_LIMIT,
    }

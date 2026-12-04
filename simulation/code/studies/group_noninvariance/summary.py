"""Deterministic aggregation and comparison summaries."""
from collections import defaultdict
from math import ceil, isfinite
from statistics import mean


SMOKE_R = 2000
WORKERS = 18


def forecast(rows, smoke_records, finish_seconds, peak_bytes, disk_bytes):
    unit_cpu = mean(row["cpu_seconds"] / row["R"] for row in smoke_records)
    selected = {row["id"]: row["R"] for row in rows}

    def divide():
        return sum(unit_cpu * row["J"] * (row["nr"] + row["nf"]) / 40000
                   * selected.get(row["id"], 0) for row in rows) / WORKERS

    trials = [{"step": 0, "cells": len(selected), "wall_seconds": divide()}]
    for step in (1, 2, 3):
        if trials[-1]["wall_seconds"] <= 86400:
            break
        if step == 1:
            selected = {i: r for i, r in selected.items() if rows[i]["shape"] == "skew"}
        elif step == 2:
            selected = {i: 50000 if rows[i]["nr"] == 1000 else r for i, r in selected.items()}
        else:
            selected = {i: r for i, r in selected.items()
                        if not (rows[i]["J"] == 20 and rows[i]["k_ni"] == 10)}
        trials.append({"step": step, "cells": len(selected), "wall_seconds": divide()})
    projected = trials[-1]["wall_seconds"]
    wall_limit = min(3 * 86400, 2 * projected + 2 * finish_seconds)
    counts = sum(ceil(selected[i] / chunk_size(rows[i], unit_cpu)) for i in selected)
    return {"unit_cpu_seconds_at_40000": unit_cpu, "trials": trials, "selected": selected,
            "eligible": projected <= 86400 and peak_bytes <= 15 * 1024**3,
            "projected_wall_seconds": projected, "peak_working_set_bytes": peak_bytes,
            "finish_seconds": finish_seconds, "W": wall_limit, "S": wall_limit - 2 * finish_seconds,
            "chunk_count": counts, "estimated_chunk_storage_bytes": ceil(disk_bytes * counts / len(smoke_records)),
            "chunk_storage_files": WORKERS, "estimated_total_run_files_upper_bound": 3 * WORKERS + 24}


def chunk_size(row, unit_cpu):
    cost = unit_cpu * row["J"] * (row["nr"] + row["nf"]) / 40000
    return max(50, min(25000, int(150 / cost / 50) * 50))


def aggregate(rows, planned, parts, wilson, methods):
    grouped = defaultdict(list)
    for part in parts:
        grouped[part["id"]].append(part)
    output = []
    for row in rows:
        i = row["id"]
        if i not in planned:
            continue
        pieces = sorted(grouped[i], key=lambda p: p["start"])
        end = 0
        for piece in pieces:
            assert piece["parameter_sha"] == row["parameter_sha"]
            assert piece["seed_position"] == row["seed_position"]
            assert end <= piece["start"] < piece["stop"] <= planned[i]
            assert piece["R"] == piece["stop"] - piece["start"]
            end = piece["stop"]
        n = sum(p["R"] for p in pieces)
        base = {k: v for k, v in row.items() if k != "parameters"}
        base.update(R_target=planned[i], R=n, status="missing",
                    cpu_seconds=sum(p["cpu_seconds"] for p in pieces))
        for key in ("Welch", "pooled", "zero_equal", "zero_unequal"):
            base[key] = sum(p[key] for p in pieces)
        if pieces and pieces[0].get("analytic"):
            base.update(pieces[0]["analytic"])
        if n == planned[i]:
            base["status"] = "numerical_failure" if base["numerical_failures"] else "complete"
            base["mc"] = {}
            for key in ("Welch", "pooled"):
                rate = base[key] / n
                lo, hi = wilson(base[key], n)
                # Respect exact boundary endpoints despite floating-point cancellation.
                lo = 0. if base[key] == 0 and abs(lo) <= 1e-15 else lo
                hi = 1. if base[key] == n and abs(hi - 1.) <= 1e-15 else hi
                valid = all(isfinite(x) for x in (rate, lo, hi)) and 0 <= lo <= rate <= hi <= 1
                base["mc"][key] = {"rate": rate, "ci": [lo, hi] if valid else None}
                if not valid:
                    base["numerical_failures"].append({"method": key + "_MC", "output": repr((rate, lo, hi))})
                    base["status"] = "numerical_failure"
            base["comparison"] = {}
            for method, test in methods.items():
                val, observed = base[method], base["mc"][test]
                if observed["ci"] is None:
                    base["comparison"][method] = {"error_pp": None, "inside": False, "within_1pp": False,
                                                  "mismatch": None, "straddles_10pct": None}
                    continue
                lo, hi = observed["ci"]
                if val is None:
                    base["comparison"][method] = {"error_pp": None, "inside": False, "within_1pp": False,
                                                  "mismatch": None, "straddles_10pct": lo <= .10 <= hi}
                    continue
                error = 100 * (val - observed["rate"])
                base["comparison"][method] = {
                    "error_pp": error, "inside": lo <= val <= hi, "within_1pp": abs(error) <= 1.,
                    "mismatch": (val >= .10) != (observed["rate"] >= .10),
                    "straddles_10pct": lo <= .10 <= hi,
                }
        output.append(base)
    return output


def selections(results):
    yield "all", results
    yield "main_noninvariant", [r for r in results if r["shape"] == "skew" and r["mode"] != "P0"]
    yield "main_P0", [r for r in results if r["shape"] == "skew" and r["mode"] == "P0"]
    for mode in ("P0", "P1a", "P1b", "P2a", "P2b", "P3", "P4", "P5"):
        yield mode, [r for r in results if r["mode"] == mode]
    for nr, nf in ((100, 100), (200, 100), (1000, 1000)):
        yield f"n_{nr}_{nf}", [r for r in results if (r["nr"], r["nf"]) == (nr, nf)]
    for c in (2, 5, 7):
        yield f"C_{c}", [r for r in results if r["C"] == c]
    yield "symmetric", [r for r in results if r["shape"] == "symmetric"]


def metrics(records, method):
    compared = [r for r in records if r["status"] != "missing"]
    measured = [(r, r["comparison"][method]) for r in compared]
    errors = sorted([(r["id"], abs(m["error_pp"])) for r, m in measured if m["error_pp"] is not None],
                    key=lambda item: (-item[1], item[0]))
    alarms = [[0, 0], [0, 0]]
    unknown_alarm = []
    for row, m in measured:
        if row["alarm"] is None:
            unknown_alarm.append(row["id"])
        else:
            alarms[int(row["alarm"])][int(not m["within_1pp"])] += 1
    by_r = {}
    for n in sorted({r["R"] for r in compared}):
        subset = [m for r, m in measured if r["R"] == n]
        by_r[n] = {"n": len(subset), "inside": sum(m["inside"] for m in subset)}
    n = len(measured)
    inside = sum(m["inside"] for r, m in measured)
    within = sum(m["within_1pp"] for r, m in measured)
    return {
        "planned": len(records), "denominator": n, "finite_errors": len(errors),
        "mae_pp": mean(x[1] for x in errors) if errors else None,
        "maximum_pp": errors[0][1] if errors else None,
        "maximum_ids": [i for i, error in errors if error == errors[0][1]],
        "worst_20_ids": [i for i, error in errors[:20]],
        "inside": inside, "inside_proportion": inside / n if n else None,
        "within_1pp": within, "within_1pp_proportion": within / n if n else None,
        "mismatches": [{"id": r["id"], "straddles_10pct": m["straddles_10pct"]}
                       for r, m in measured if m["mismatch"]],
        "classifiable": len(errors), "alarm_x_error": alarms, "unknown_alarm": unknown_alarm,
        "missing": [r["id"] for r in records if r["status"] == "missing"],
        "numerical_failures": [r["id"] for r, m in measured if m["error_pp"] is None],
        "clipped": [r["id"] for r in compared if r["clipped"]],
        "outside_1pp": [r["id"] for r, m in measured if not m["within_1pp"]],
        "inside_by_R": by_r,
    }


def summarize(results, methods, reductions):
    groups = {name: {method: metrics(group, method) for method in methods}
              for name, group in selections(results)}
    ni = groups["main_noninvariant"]["corrected"]
    p0 = groups["main_P0"]["corrected"]
    finished = ni["denominator"] + p0["denominator"]
    complete = finished == 387 and not reductions
    mae_diff = ni["mae_pp"] - p0["mae_pp"] if None not in (ni["mae_pp"], p0["mae_pp"]) else None
    inside_diff = (ni["inside_proportion"] - p0["inside_proportion"]
                   if None not in (ni["inside_proportion"], p0["inside_proportion"]) else None)
    inaccurate = defaultdict(list)
    for row in results:
        if (row["shape"] == "skew" and row["status"] != "missing"
                and not row["comparison"]["corrected"]["within_1pp"]):
            key = f'{row["mode"]}:({row["nr"]},{row["nf"]})'
            inaccurate[key].append(row["id"])
    return {"groups": groups, "wording": {
        "complete_main_grid": complete, "main_completed": finished, "expected": 387,
        "absolute": (ni["inside_proportion"] >= .90 and ni["mae_pp"] <= 1.
                     if complete and ni["mae_pp"] is not None else None),
        "relative": mae_diff <= .5 and inside_diff >= -.05 if complete and mae_diff is not None else None,
        "mae_difference_pp": mae_diff, "interval_hit_difference_pp": None if inside_diff is None else 100 * inside_diff,
        "inaccurate_ids_by_mode_n": dict(inaccurate),
    }}

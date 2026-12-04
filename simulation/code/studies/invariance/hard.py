import time

import numpy as np


def run(app, exact, mc, cell):
    d, mode = cell["design"], cell["mode"]
    kind = cell["kind"]
    out = dict(design=d, kind=kind, mode=mode, approximation={}, diagnostics={})
    t0, c0 = time.perf_counter(), time.process_time()
    if kind in ("unit", "recheck"):
        seeds = mc.seeds(d, mode, cell["reps"], cell.get("start", 0))
        out["mc"] = mc.mc(app, d, seeds)
        if kind == "unit":
            out["wilson99"] = {key: mc.wilson(out["mc"][key], cell["reps"], .99)
                               for key in ("Welch", "pooled")}
            out["wilson9999"] = {key: mc.wilson(out["mc"][key], cell["reps"], .9999)
                                 for key in ("Welch", "pooled")}
            try:
                diagnostics = mc.diagnostics(app, d)
                if not all(np.isfinite(value).all() for value in diagnostics.values()):
                    raise ArithmeticError(f"nonfinite diagnostics: {diagnostics!r}")
                out["diagnostics"] = diagnostics
                out["approximation"] = mc.approximations(app, d)
            except (ValueError, RuntimeError, ArithmeticError) as exc:
                out["numerical_failure"] = dict(type=type(exc).__name__, message=str(exc))
    if kind == "exact" or (kind == "unit" and d["section"] == "small-support"):
        start = time.perf_counter()
        try:
            out["exact"] = exact.exact(app.api.core, d)
        except (ArithmeticError, ValueError) as exc:
            out["exact_failure"] = dict(type=type(exc).__name__, message=str(exc))
        out["exact_wall_seconds"] = time.perf_counter()-start
    return dict(out, wall_seconds=time.perf_counter()-t0, cpu_seconds=time.process_time()-c0)

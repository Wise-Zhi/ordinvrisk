import ctypes
import importlib.util
import os
from pathlib import Path
import sys
import time

os.environ.update(dict.fromkeys((
    "OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS",
    "NUMEXPR_NUM_THREADS", "BLIS_NUM_THREADS",
), "1"))
sys.dont_write_bytecode = True

HERE = Path(__file__).resolve().parent
CODE = HERE.parents[1]

import numpy as np
from scipy.special import logit


def _load(path, name):
    spec = importlib.util.spec_from_file_location(name, Path(path).resolve())
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod


core = _load(HERE / "core_intervals.py", "historical_core_intervals")


def load_cpp_dll(dll_path, expected_sha=None):
    p = Path(dll_path).resolve()
    if not p.exists():
        sys.exit(f"C++ DLL not found: {p}")
    if expected_sha:
        actual = core.sha256_file(p)
        if actual.lower() != expected_sha.lower():
            sys.exit(f"C++ DLL SHA mismatch: actual={actual} expected={expected_sha} path={p}")
    if hasattr(os, "add_dll_directory"):
        with os.add_dll_directory(str(p.parent)):
            lib = ctypes.CDLL(str(p))
    else:
        lib = ctypes.CDLL(str(p))
    lib.ordinvrisk_init_gh.argtypes = [ctypes.c_char_p]
    lib.ordinvrisk_init_gh.restype = ctypes.c_int
    lib.ordinvrisk_eval_corrected.argtypes = [
        ctypes.c_int, ctypes.c_int,
        ctypes.POINTER(ctypes.c_double), ctypes.POINTER(ctypes.c_double), ctypes.POINTER(ctypes.c_double),
        ctypes.POINTER(ctypes.c_double), ctypes.POINTER(ctypes.c_double), ctypes.POINTER(ctypes.c_double),
        ctypes.c_double, ctypes.c_double, ctypes.c_double,
        ctypes.c_int, ctypes.POINTER(ctypes.c_double),
    ]
    lib.ordinvrisk_eval_corrected.restype = ctypes.c_int
    extdata = CODE.parents[1] / "ordinvrisk-R/inst/extdata"
    rc = lib.ordinvrisk_init_gh(str(extdata).encode("utf-8"))
    if rc != 0:
        sys.exit(f"ordinvrisk_init_gh failed with code {rc}")
    # Register SciPy's exact C ndtr function pointer if exported by the DLL
    normal_cdf = "internal"
    if hasattr(lib, "ordinvrisk_set_pnorm_fn"):
        import scipy.special.cython_special as _cs
        _cap = _cs.__pyx_capi__.get("__pyx_fuse_1ndtr")
        if _cap is not None:
            normal_cdf = "scipy.ndtr"
            _get_name = ctypes.pythonapi.PyCapsule_GetName
            _get_name.argtypes = [ctypes.py_object]
            _get_name.restype = ctypes.c_char_p
            _get_ptr = ctypes.pythonapi.PyCapsule_GetPointer
            _get_ptr.argtypes = [ctypes.py_object, ctypes.c_char_p]
            _get_ptr.restype = ctypes.c_void_p
            _ptr = _get_ptr(_cap, _get_name(_cap))
            lib.ordinvrisk_set_pnorm_fn.argtypes = [ctypes.c_void_p]
            lib.ordinvrisk_set_pnorm_fn.restype = None
            lib.ordinvrisk_set_pnorm_fn(ctypes.c_void_p(_ptr))
    return lib, {"library": str(p), "normal_cdf": normal_cdf}


def make_ps_rng(settings, k, r, smoke):
    if smoke:
        seed = np.random.SeedSequence(settings["seeds"]["smoke_root"]).spawn(2)[1].spawn(14)[k].spawn(20)[r]
    else:
        seed = np.random.SeedSequence(settings["seeds"]["formal_PS"]).spawn(14)[k].spawn(500)[r]
    return np.random.Generator(np.random.PCG64(seed))


def run_one_m(cell, est, gen, num, lib, parameters, res, settings):
    k = int(cell["k"])
    r = int(cell["r"])
    c = k - 8
    cond = settings["conditions"][k]
    nr, nf = int(cond["nr"]), int(cond["nf"])
    p_true = parameters[cond["truth"]]
    smoke = bool(cell["smoke"])
    run_d2 = bool(cell["run_d2"])
    run_ps = bool(cell["run_ps"])
    run_hessian_check = bool(cell["run_hessian_check"])
    M_ps = int(cell["M_ps"])
    z_val = float(settings["z_value"])
    h_grad = float(settings["h_grad"])
    h_hess = float(settings["h_hess"])
    h_hess_chk = float(settings["h_hess_check"])
    d2_ps_timeout = float(cell.get("d2_ps_timeout", settings["d2_ps_timeout_seconds"]))

    out = {
        "k": k, "r": r, "part": "M", "source_condition": c,
        "pre_class": "usable_fit",
        "cpu_cov": 0.0, "cpu_d1": 0.0, "cpu_d2": 0.0, "cpu_ps": 0.0,
        "cpu_hess_check": 0.0,
        "interval_a": {"status": "unplanned"},
        "D1": {"status": "unplanned"},
        "D2": {"status": "unplanned"},
        "PS": {"status": "unplanned"},
        "m_regression": None,
        "hessian_check": None,
    }

    # Reconstruct historical dataset from saved seed
    seed = np.random.SeedSequence(res["root"], spawn_key=tuple(res["spawn_key"]))
    rng_data = np.random.Generator(np.random.PCG64(seed))
    data = [gen.draw(p_true, rng_data, nr, False), gen.draw(p_true, rng_data, nf, True)]

    # 1. Recompute observed information and V_hat at saved fit_starts (no re-optimization)
    t0 = time.process_time()
    try:
        starts = res["fit_starts"]
        if any((not np.isfinite(s["ll"])) or (not np.all(np.isfinite(s["x"]))) for s in starts):
            raise ValueError("nonfinite_fit_starts")
        diagnosis = est.diagnose(data, "M1", starts)
        if diagnosis["near_singular"]:
            raise ValueError("near_singular_observed_information")
        full_cov = np.linalg.inv(np.asarray(diagnosis["information"], dtype=float))
        eig_full = np.linalg.eigvalsh(full_cov)
        if (not np.all(np.isfinite(full_cov))) or eig_full[0] <= 0.0:
            raise ValueError("non_pd_full_inverse_information")
        V_hat = 0.5 * (full_cov[:35, :35] + full_cov[:35, :35].T)
        eig_v = np.linalg.eigvalsh(V_hat)
        if (not np.all(np.isfinite(V_hat))) or eig_v[0] <= 0.0:
            raise ValueError("non_pd_V_hat")
    except Exception as exc:
        out["cpu_cov"] = time.process_time() - t0
        out["pre_class"] = "cov_unavailable"
        out["cov_error"] = str(exc)
        for m in ("interval_a", "D1", "D2", "PS"):
            out[m] = {"status": "unavailable", "reason": f"cov_unavailable: {exc}"}
        return out
    out["cpu_cov"] = time.process_time() - t0

    # 2. Recompute historical interval a using historical frozen numerical.delta (unchanged)
    try:
        a_res = num.delta(diagnosis, nr, nf)
        if "outputs" in a_res and "corrected" in a_res["outputs"]:
            ac = a_res["outputs"]["corrected"]
            ci_a = ac["interval"]
            if all(np.isfinite(ci_a)) and 0.0 <= ci_a[0] <= ci_a[1] <= 1.0:
                out["interval_a"] = {
                    "status": "available",
                    "point": float(ac["point"]),
                    "lower": float(ci_a[0]),
                    "upper": float(ci_a[1]),
                    "reason": None,
                }
            else:
                out["interval_a"] = {"status": "unavailable", "reason": "invalid_interval_a_bounds"}
        else:
            out["interval_a"] = {"status": "unavailable", "reason": str(a_res.get("reason", "delta_failed"))}
    except Exception as exc:
        out["interval_a"] = {"status": "unavailable", "reason": f"interval_a_error: {exc}"}

    # M-part regression check against historical saved interval a (must be <= 1e-8)
    saved_a = res.get("a")
    if saved_a is not None and out["interval_a"]["status"] == "available":
        saved_ci = saved_a["interval"]
        recomp_ci = [out["interval_a"]["lower"], out["interval_a"]["upper"]]
        max_diff = max(abs(recomp_ci[0] - saved_ci[0]), abs(recomp_ci[1] - saved_ci[1]))
        passed = bool(max_diff <= 1e-8)
        out["m_regression"] = {
            "saved_interval": saved_ci,
            "recomputed_interval": recomp_ci,
            "max_abs_diff": float(max_diff),
            "passed": passed,
        }
        if smoke and not passed:
            out["D1"] = {"status": "unrun", "reason": "m_regression_failed"}
            out["D2"] = {"status": "unrun", "reason": "m_regression_failed"}
            out["PS"] = {"status": "unrun", "reason": "m_regression_failed"}
            return out
    elif smoke:
        out["m_regression"] = {"passed": False, "reason": "saved_or_recomputed_a_missing"}
        out["D1"] = {"status": "unrun", "reason": "m_regression_failed"}
        out["D2"] = {"status": "unrun", "reason": "m_regression_failed"}
        out["PS"] = {"status": "unrun", "reason": "m_regression_failed"}
        return out

    theta_hat = np.asarray(diagnosis["best"]["x"], dtype=float)[:35]
    if lib is None:
        def r_fn(theta):
            x36 = np.empty(36, dtype=float)
            x36[:35] = theta
            x36[35] = 0.0
            p = est.unpack(x36, "M1")
            if not (np.all(np.isfinite(p["lambda"])) and np.all(np.isfinite(p["tau"])) and np.all(np.isfinite(p["theta_f"]))):
                raise ValueError("nonfinite_unpacked")
            if np.any(p["lambda"] <= 0) or np.any(p["theta_f"] <= 0) or np.any(np.diff(p["tau"], axis=1) <= 0):
                raise ValueError("invalid_unpacked_domain")
            raw = num.risk.evaluate_arrays(p["lambda"], p["tau"], np.ones(5), p["theta_f"], nr, nf, 0.0)
            return float(raw["corrected"])

    else:
        ones5 = np.ones(5, dtype=np.float64)
        p_ones5 = ones5.ctypes.data_as(ctypes.POINTER(ctypes.c_double))
        nr_d = float(nr)
        nf_d = float(nf)
        eval_fn = lib.ordinvrisk_eval_corrected
        out_c = ctypes.c_double()
        out_ptr = ctypes.byref(out_c)
        c_double_p = ctypes.POINTER(ctypes.c_double)

        def r_fn(theta):
            x36 = np.empty(36, dtype=float)
            x36[:35] = theta
            x36[35] = 0.0
            p = est.unpack(x36, "M1")
            lam = np.ascontiguousarray(p["lambda"], dtype=np.float64)
            tau = np.ascontiguousarray(p["tau"], dtype=np.float64)
            tf = np.ascontiguousarray(p["theta_f"], dtype=np.float64)
            if not (np.all(np.isfinite(lam)) and np.all(np.isfinite(tau)) and np.all(np.isfinite(tf))):
                raise ValueError("nonfinite_unpacked")
            if np.any(lam <= 0) or np.any(tf <= 0) or np.any(np.diff(tau, axis=1) <= 0):
                raise ValueError("invalid_unpacked_domain")
            p_lam = lam.ctypes.data_as(c_double_p)
            p_tau = tau.ctypes.data_as(c_double_p)
            p_tf = tf.ctypes.data_as(c_double_p)
            rc = eval_fn(
                lam.shape[0], tau.shape[1],
                p_lam, p_tau, p_ones5,
                p_lam, p_tau, p_tf,
                1.0, nr_d, nf_d, 0, out_ptr
            )
            if rc != 0 or not np.isfinite(out_c.value):
                raise ValueError(f"cpp_risk_error_{rc}")
            return float(out_c.value)

    def g_fn(theta):
        rv = r_fn(theta)
        if not (np.isfinite(rv) and 0.0 < rv < 1.0):
            raise ValueError("r_outside_open_0_1")
        return float(logit(rv))

    # 3. D1
    t0 = time.process_time()
    d1 = core.d1_from_risk(theta_hat, V_hat, r_fn, h=h_grad, z=z_val)
    out["cpu_d1"] = time.process_time() - t0
    if d1["available"]:
        out["D1"] = {
            "status": "available",
            "point": d1["point"],
            "lower": d1["lower"],
            "upper": d1["upper"],
            "se_g": d1["se_g"],
            "reason": None,
        }
        grad_g_cached = d1["grad_g"]
    else:
        out["D1"] = {"status": "unavailable", "reason": d1["reason"]}
        grad_g_cached = None

    # Combined time limit for D2 + PS (600s per prior section 2.3; overridable for timeout fixture)
    d2_ps_deadline = time.perf_counter() + d2_ps_timeout

    # 4. D2
    if run_d2:
        t0 = time.process_time()
        d2 = core.d2_from_g(
            theta_hat, V_hat, g_fn, grad_g=grad_g_cached,
            h_grad=h_grad, h_hess=h_hess, z=z_val, deadline=d2_ps_deadline, to_prob=True
        )
        out["cpu_d2"] = time.process_time() - t0
        if d2["available"]:
            out["D2"] = {
                "status": "available",
                "point": d2["point"],
                "lower": d2["lower"],
                "upper": d2["upper"],
                "c": d2["c"],
                "v": d2["v"],
                "tr_HV": d2["tr_HV"],
                "tr_HV2": d2["tr_HV2"],
                "reason": None,
            }
        else:
            out["D2"] = {"status": "unavailable", "reason": d2["reason"]}

    # 5. PS (Section 2.6: if budget expired during D2, PS is recorded as timeout_not_started)
    if run_ps:
        if (out["D2"].get("status") == "unavailable" and out["D2"].get("reason") == "timeout") or (
            time.perf_counter() > d2_ps_deadline
        ):
            out["PS"] = {
                "status": "unavailable",
                "reason": "timeout_not_started",
                "n_invalid": None,
                "M": M_ps,
            }
        else:
            rng_ps = make_ps_rng(settings, k, r, smoke)
            t0 = time.process_time()
            ps = core.ps_from_risk(
                theta_hat, V_hat, r_fn, rng_ps,
                M=M_ps, max_invalid_rate=float(settings["ps_max_invalid_rate"]),
                deadline=d2_ps_deadline
            )
            out["cpu_ps"] = time.process_time() - t0
            if ps["available"]:
                out["PS"] = {
                    "status": "available",
                    "point": ps["point"],
                    "lower": ps["lower"],
                    "upper": ps["upper"],
                    "n_valid": ps["n_valid"],
                    "n_invalid": ps["n_invalid"],
                    "invalid_rate": ps["invalid_rate"],
                    "M": ps["M"],
                    "reason": None,
                }
            else:
                out["PS"] = {
                    "status": "unavailable",
                    "reason": ps["reason"],
                    "n_invalid": ps.get("n_invalid"),
                    "M": ps.get("M"),
                }

    # 6. Optional Hessian step check (h = 2e-4 vs 1e-4) in smoke mode; timed separately
    if run_hessian_check and out["D2"].get("status") == "available":
        t0 = time.process_time()
        d2_2e4 = core.d2_from_g(
            theta_hat, V_hat, g_fn, grad_g=grad_g_cached,
            h_grad=h_grad, h_hess=h_hess_chk, z=z_val, deadline=None, to_prob=True
        )
        out["cpu_hess_check"] = time.process_time() - t0
        if d2_2e4["available"]:
            t1, t2 = out["D2"]["tr_HV"], d2_2e4["tr_HV"]
            s1, s2 = out["D2"]["tr_HV2"], d2_2e4["tr_HV2"]
            rel_tr = abs(t2 - t1) / max(abs(t1), 1e-15)
            rel_tr2 = abs(s2 - s1) / max(abs(s1), 1e-15)
            out["hessian_check"] = {
                "tr_HV_1e4": t1, "tr_HV_2e4": t2, "rel_diff_tr_HV": float(rel_tr),
                "tr_HV2_1e4": s1, "tr_HV2_2e4": s2, "rel_diff_tr_HV2": float(rel_tr2),
            }
        else:
            out["hessian_check"] = {"error": d2_2e4["reason"]}

    return out



"""prior shared interval computation (D1, D2, PS), atomic I/O, SHA, and Windows memory."""

from datetime import datetime, timezone
import hashlib
import importlib.util
import json
import os
from pathlib import Path
import threading
import time
import uuid

import numpy as np
from scipy.special import expit, logit

_WRITE_LOCK = threading.Lock()
ATOMIC_RETRIES = 0
Z_DEFAULT = 1.959964


def sha256_file(path):
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()


def load_module(path, name):
    spec = importlib.util.spec_from_file_location(name, Path(path).resolve())
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


def now_iso():
    return datetime.now(timezone.utc).astimezone().isoformat()


def atomic_write_json(path, obj, *, max_retries=8):
    global ATOMIC_RETRIES
    path = Path(path)
    path.parent.mkdir(parents=True, exist_ok=True)
    payload = json.dumps(obj, ensure_ascii=False, indent=2).encode("utf-8")
    with _WRITE_LOCK:
        tmp = path.parent / f".{path.name}.{os.getpid()}.{uuid.uuid4().hex}.tmp"
        tmp.write_bytes(payload)
        for attempt in range(max_retries):
            try:
                os.replace(tmp, path)
                return
            except PermissionError:
                ATOMIC_RETRIES += 1
                if attempt == max_retries - 1:
                    try:
                        tmp.unlink(missing_ok=True)
                    except OSError:
                        pass
                    raise
                time.sleep(0.05 * (2 ** attempt))


def d1_from_risk(theta_hat, V_hat, r_fn, *, h=1e-5, z=Z_DEFAULT):
    """First-order delta on logit scale: grad_g = grad_R / (R0 * (1 - R0))."""
    theta_hat = np.asarray(theta_hat, dtype=float)
    V_hat = np.asarray(V_hat, dtype=float)
    p = len(theta_hat)
    try:
        r0 = float(r_fn(theta_hat))
    except Exception as exc:
        return {"available": False, "reason": f"point_eval_error: {exc}"}
    if not (np.isfinite(r0) and 0.0 < r0 < 1.0):
        return {"available": False, "reason": "point_outside_open_0_1", "point": r0 if np.isfinite(r0) else None}
    g0 = float(logit(r0))
    grad_r = np.empty(p, dtype=float)
    try:
        for i in range(p):
            xp = theta_hat.copy(); xp[i] += h
            xm = theta_hat.copy(); xm[i] -= h
            rp = float(r_fn(xp))
            rm = float(r_fn(xm))
            if not (np.isfinite(rp) and np.isfinite(rm)):
                return {"available": False, "reason": "nonfinite_gradient_eval", "point": r0}
            grad_r[i] = (rp - rm) / (2.0 * h)
    except Exception as exc:
        return {"available": False, "reason": f"gradient_eval_error: {exc}", "point": r0}
    grad_g = grad_r / (r0 * (1.0 - r0))
    if not np.all(np.isfinite(grad_g)):
        return {"available": False, "reason": "nonfinite_grad_g", "point": r0}
    var_g = float(grad_g @ V_hat @ grad_g)
    if not (np.isfinite(var_g) and var_g > 0.0):
        return {"available": False, "reason": "nonpositive_or_nonfinite_variance", "point": r0, "var_g": None if not np.isfinite(var_g) else var_g}
    se_g = float(np.sqrt(var_g))
    ci = [float(expit(g0 - z * se_g)), float(expit(g0 + z * se_g))]
    if not (all(np.isfinite(ci)) and 0.0 <= ci[0] <= ci[1] <= 1.0):
        return {"available": False, "reason": "invalid_interval_bounds", "point": r0}
    return {
        "available": True,
        "reason": None,
        "point": r0,
        "g0": g0,
        "var_g": var_g,
        "se_g": se_g,
        "lower": ci[0],
        "upper": ci[1],
        "grad_g": grad_g,
    }


def hessian_central(theta_hat, g_fn, *, h=1e-4, deadline=None):
    """Central-difference Hessian of scalar g_fn: 3-point diagonal, 4-point off-diagonal."""
    theta_hat = np.asarray(theta_hat, dtype=float)
    p = len(theta_hat)
    g0 = float(g_fn(theta_hat))
    if not np.isfinite(g0):
        raise ValueError("nonfinite_g0")
    H = np.zeros((p, p), dtype=float)
    step_squared = h * h
    four_step_squared = 4.0 * step_squared
    for i in range(p):
        if deadline is not None and time.perf_counter() > deadline:
            raise TimeoutError("d2_ps_timeout")
        xp = theta_hat.copy(); xp[i] += h
        xm = theta_hat.copy(); xm[i] -= h
        gp = float(g_fn(xp))
        gm = float(g_fn(xm))
        if not (np.isfinite(gp) and np.isfinite(gm)):
            raise ValueError("nonfinite_hessian_diag")
        H[i, i] = (gp - 2.0 * g0 + gm) / step_squared
        for j in range(i):
            xpp = theta_hat.copy(); xpp[i] += h; xpp[j] += h
            xpm = theta_hat.copy(); xpm[i] += h; xpm[j] -= h
            xmp = theta_hat.copy(); xmp[i] -= h; xmp[j] += h
            xmm = theta_hat.copy(); xmm[i] -= h; xmm[j] -= h
            val = (float(g_fn(xpp)) - float(g_fn(xpm)) - float(g_fn(xmp)) + float(g_fn(xmm))) / four_step_squared
            if not np.isfinite(val):
                raise ValueError("nonfinite_hessian_offdiag")
            H[i, j] = H[j, i] = val
    return g0, H


def d2_from_g(theta_hat, V_hat, g_fn, *, grad_g=None, h_grad=1e-5, h_hess=1e-4, z=Z_DEFAULT, deadline=None, to_prob=True):
    """Second-order delta on g scale. Returns center c, variance v, tr_HV, tr_HV2, and interval."""
    theta_hat = np.asarray(theta_hat, dtype=float)
    V_hat = np.asarray(V_hat, dtype=float)
    p = len(theta_hat)
    try:
        g0, H = hessian_central(theta_hat, g_fn, h=h_hess, deadline=deadline)
    except TimeoutError:
        return {"available": False, "reason": "timeout"}
    except Exception as exc:
        return {"available": False, "reason": f"hessian_error: {exc}"}
    if grad_g is None:
        grad_g = np.empty(p, dtype=float)
        try:
            for i in range(p):
                xp = theta_hat.copy(); xp[i] += h_grad
                xm = theta_hat.copy(); xm[i] -= h_grad
                grad_g[i] = (float(g_fn(xp)) - float(g_fn(xm))) / (2.0 * h_grad)
        except Exception as exc:
            return {"available": False, "reason": f"grad_g_error: {exc}"}
    grad_g = np.asarray(grad_g, dtype=float)
    if not (np.all(np.isfinite(grad_g)) and np.all(np.isfinite(H))):
        return {"available": False, "reason": "nonfinite_grad_or_hess"}
    HV = H @ V_hat
    tr_HV = float(np.trace(HV))
    tr_HV2 = float(np.sum(HV * HV.T))
    var_1 = float(grad_g @ V_hat @ grad_g)
    c = g0 - 0.5 * tr_HV
    v = var_1 + 0.5 * tr_HV2
    if not (np.isfinite(c) and np.isfinite(v) and v > 0.0):
        return {"available": False, "reason": "nonpositive_or_nonfinite_d2_var", "c": None if not np.isfinite(c) else c, "v": None if not np.isfinite(v) else v}
    se = float(np.sqrt(v))
    if to_prob:
        pt = float(expit(c))
        ci = [float(expit(c - z * se)), float(expit(c + z * se))]
        if not (np.isfinite(pt) and all(np.isfinite(ci)) and 0.0 <= ci[0] <= ci[1] <= 1.0):
            return {"available": False, "reason": "invalid_d2_bounds"}
        return {
            "available": True, "reason": None,
            "point": pt, "lower": ci[0], "upper": ci[1],
            "c": c, "v": v, "tr_HV": tr_HV, "tr_HV2": tr_HV2, "var_1": var_1,
        }
    return {
        "available": True, "reason": None,
        "c": c, "v": v, "tr_HV": tr_HV, "tr_HV2": tr_HV2, "var_1": var_1,
        "lower_g": c - z * se, "upper_g": c + z * se,
    }


def ps_from_risk(theta_hat, V_hat, r_fn, rng, *, M=2000, max_invalid_rate=0.05, deadline=None):
    """Joint asymptotic parametric sampling with Cholesky decomposition."""
    theta_hat = np.asarray(theta_hat, dtype=float)
    V_hat = np.asarray(V_hat, dtype=float)
    p = len(theta_hat)
    try:
        L = np.linalg.cholesky(V_hat)
    except np.linalg.LinAlgError:
        return {"available": False, "reason": "V_not_positive_definite", "n_invalid": M, "M": M}
    Z = rng.standard_normal((M, p))
    draws = theta_hat[None, :] + Z @ L.T
    valid = []
    n_invalid = 0
    for m in range(M):
        if deadline is not None and (m & 31) == 0 and time.perf_counter() > deadline:
            return {"available": False, "reason": "timeout", "n_invalid": n_invalid, "M": M}
        try:
            val = float(r_fn(draws[m]))
            if np.isfinite(val) and 0.0 <= val <= 1.0:
                valid.append(val)
            else:
                n_invalid += 1
        except Exception:
            n_invalid += 1
    invalid_rate = n_invalid / float(M)
    if invalid_rate > max_invalid_rate or len(valid) == 0:
        return {
            "available": False,
            "reason": "invalid_rate_gt_5pct",
            "n_invalid": n_invalid,
            "invalid_rate": invalid_rate,
            "M": M,
        }
    arr = np.asarray(valid, dtype=float)
    q_low, q_high = np.quantile(arr, [0.025, 0.975])
    med = float(np.median(arr))
    return {
        "available": True,
        "reason": None,
        "point": med,
        "lower": float(q_low),
        "upper": float(q_high),
        "n_valid": len(valid),
        "n_invalid": n_invalid,
        "invalid_rate": invalid_rate,
        "M": M,
    }

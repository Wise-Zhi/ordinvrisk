"""Public computation interface for pooled and Welch two-sample t rejection rates."""
from collections.abc import Mapping
from threading import RLock
import numpy as np

from . import core, cumulants, corrected, pooled as pooled_candidates

_LOCK = RLock()


def validate_params(params):
    """Validate model parameter dictionary."""
    if not isinstance(params, Mapping):
        raise ValueError("params must be a mapping")
    if params.get("link", "probit") != "probit":
        raise ValueError("only probit link is supported")
    if params.get("distribution", "normal") != "normal" or params.get("psi", 1.0) != 1.0:
        raise ValueError("only normal N(alpha, 1) latent distribution is supported")
    try:
        lam = np.asarray(params["lambda"], dtype=float)
        tau = np.asarray(params["tau"], dtype=float)
        tr = np.asarray(params.get("theta_r", np.ones(len(lam))), dtype=float)
        tf = np.asarray(params["theta_f"], dtype=float)
        alpha = np.asarray(params.get("alpha", 0.0), dtype=float)
    except (KeyError, TypeError, ValueError) as exc:
        raise ValueError("missing or malformed parameter arrays: " + str(exc)) from exc
    if (lam.ndim != 1 or not len(lam) or tau.ndim != 2 or tau.shape[0] != len(lam)
            or tr.shape != lam.shape or tf.shape != lam.shape or alpha.ndim != 0):
        raise ValueError("shape mismatch: lambda/theta must be (J,), tau (J, C-1), alpha scalar")
    if tau.shape[1] < 1:
        raise ValueError("C must be >= 2")
    if params.get("C", tau.shape[1] + 1) != tau.shape[1] + 1:
        raise ValueError("C does not match tau column count + 1")
    if not all(np.all(np.isfinite(x)) for x in [lam, tau, tr, tf, alpha]):
        raise ValueError("all parameters must be finite")
    if np.any(lam <= 0):
        raise ValueError("lambda must be > 0")
    if np.any(tr <= 0) or np.any(tf <= 0):
        raise ValueError("theta_r and theta_f must be > 0")
    if np.any(np.diff(tau, axis=1) <= 0):
        raise ValueError("thresholds must be strictly increasing per item")
    return {
        "lambda": lam.tolist(),
        "tau": tau.tolist(),
        "theta_r": tr.tolist(),
        "theta_f": tf.tolist(),
        "alpha": float(alpha),
        "C": tau.shape[1] + 1,
    }


def sample_size(n, name):
    try:
        valid = not isinstance(n, (bool, np.bool_)) and np.isfinite(n) and int(n) == n and n >= 2
    except (ValueError, TypeError, OverflowError):
        valid = False
    if not valid:
        raise ValueError(name + " must be a finite integer >= 2")
    return int(n)


def rejection_rate(params, n_r, n_f, method="corrected", test="welch"):
    """Compute approximate two-sided 5% rejection rate."""
    if method not in ("original", "corrected"):
        raise ValueError("method must be 'original' or 'corrected'")
    if test not in ("welch", "pooled"):
        raise ValueError("test must be 'welch' or 'pooled'")
    p = validate_params(params)
    nr = sample_size(n_r, "n_r")
    nf = sample_size(n_f, "n_f")
    lam = np.asarray(p["lambda"], dtype=float)
    tau = np.asarray(p["tau"], dtype=float)
    tr = np.asarray(p["theta_r"], dtype=float)
    tf = np.asarray(p["theta_f"], dtype=float)
    alpha = p["alpha"]

    with _LOCK:
        try:
            mr, vr, _, _ = core.group_moments(lam, tau, tr, 0.0)
            mf, vf, _, _ = core.group_moments(lam, tau, tf, alpha)
            if test == "pooled":
                if method == "original":
                    return float(core.rates_from_moments(mr, vr, mf, vf, nr, nf)["rates"]["pooled"])
                r_m4 = pooled_candidates.std_cumulants_group(core, lam, tau, tr, 0.0, vr)
                f_m4 = pooled_candidates.std_cumulants_group(core, lam, tau, tf, alpha, vf)
                ev = pooled_candidates.evaluate_from_cumulants(
                    core, mr, vr, r_m4["k3"], r_m4["k4"],
                    mf, vf, f_m4["k3"], f_m4["k4"], nr, nf, candidate="ii")
                return float(ev["rate"])
            else:
                if method == "original":
                    return float(core.rates_from_moments(mr, vr, mf, vf, nr, nf)["rates"]["Welch"])
                r_m3 = cumulants.group(core, lam, tau, tr, 0.0, order=3)
                f_m3 = cumulants.group(core, lam, tau, tf, alpha, order=3)
                ev = corrected.tails(core, mr, vr, r_m3["k3"], mf, vf, f_m3["k3"], nr, nf)
                return float(ev["rate"])
        finally:
            core._rate.PATHS.clear()

"""Bootstrap prefix selection, failure handling, and percentile interval rules."""
import numpy as np
from scipy.stats import skew

KEYS = ('corrected', 'original', 'K', 'D_s', 'D_u')


def prefix(units, deadline, B=500):
    eligible = {int(u['index']): u for u in units if u['completed_epoch'] <= deadline}
    result = []
    for i in range(B):
        if i not in eligible:
            break
        result.append(eligible[i])
    return result


def summarize(values, risk=False, unsigned=False):
    m = len(values)
    present = np.asarray([float(x) for x in values if x is not None], dtype=float)
    finite = present[np.isfinite(present)]
    valid = finite[((finite >= 0) & (finite <= 1)) if risk else ((finite >= 0) if unsigned else np.ones(len(finite), dtype=bool))]
    n = len(valid)
    f = m - n
    p = [int(np.count_nonzero(valid > .10))/m, (int(np.count_nonzero(valid > .10))+f)/m] if risk and m else None
    dropped = np.quantile(valid, [.025, .975]).tolist() if n else None
    degenerate = bool(risk and n and np.all(valid == valid[0]))
    if n == 0:
        label, interval = 'unavailable', None
    elif degenerate:
        label, interval = 'degenerate', None
    elif m < 500 or f > 25:
        label, interval = 'unstable', dropped
    elif f == 0:
        label, interval = 'formal', dropped
    elif risk:
        label = 'formal_conservative'
        interval = [float(np.quantile(np.r_[valid, np.zeros(f)], .025)),
                    float(np.quantile(np.r_[valid, np.ones(f)], .975))]
    else:
        label, interval = 'formal_dropped_failures', dropped
    return dict(m=m, f=f, valid=n, nonfinite=int(len(present)-len(finite)),
                out_of_bounds=int(len(finite)-n), missing=int(m-len(present)),
                label=label, interval=interval, dropped_interval=dropped,
                degenerate_value=float(valid[0]) if degenerate else None,
                P_gt_010=p, mean=float(np.mean(valid)) if n else None,
                sd=float(np.std(valid, ddof=1)) if n > 1 else None,
                skewness=float(skew(valid, bias=True)) if n > 2 and not np.all(valid == valid[0]) else None,
                descriptive_only=bool(m < 500 or f > 25))


def all_outputs(units, deadline):
    used = prefix(units, deadline)
    result = {k: summarize([u['values'][k] if u['fit_usable'] else None for u in used],
                          risk=k in KEYS[:3], unsigned=k == 'D_u') for k in KEYS}
    return dict(m=len(used), fitting_failures=sum(not u['fit_usable'] for u in used), outputs=result,
                excluded_suffix=sorted(u['index'] for u in units if u not in used))

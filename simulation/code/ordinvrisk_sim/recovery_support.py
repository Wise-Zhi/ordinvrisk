"""True data-generating parameters for the general (J, C) recovery design."""
import math
import numpy as np
from scipy.special import ndtri


def parameters(J, C):
    lam = 0.6 + 0.8 * np.arange(J) / (J - 1)
    pk = np.arange(1, C + 1, dtype=float) / (C * (C + 1) / 2)
    thresholds = np.sqrt(lam * lam + 1)[:, None] * ndtri(np.cumsum(pk)[:-1])[None, :]
    thresholds += (-0.2 + 0.4 * np.arange(J) / (J - 1))[:, None]
    tf = np.ones(J)
    tf[:math.ceil(J / 3)] = 1.6
    return dict(**{"lambda": lam}, tau=thresholds, theta_f=tf, alpha=0.0, psi=1.0)

"""prior frozen-candidate scientific adapter and delta calculations."""
import importlib.util
from pathlib import Path
import numpy as np
from scipy.special import expit, logit

_spec = importlib.util.spec_from_file_location('prior_numeric_io', Path(__file__).resolve().with_name('io08.py'))
io = importlib.util.module_from_spec(_spec)
_spec.loader.exec_module(io)
est, risk = io.load('estimation'), io.load('risk')
KEYS = ('corrected', 'original', 'K', 'D_s', 'D_u')
Z = 1.959964


def values(parameters, nr, nf):
    # The same function is used for prior points and every fitted bootstrap point.
    # alpha is intentionally omitted and evaluate_arrays explicitly receives 0.
    raw = risk.evaluate_arrays(parameters['lambda'], parameters['tau'], np.ones(5),
                               parameters['theta_f'], nr, nf, 0.)
    return {k: float(raw[k]) for k in KEYS}


def at(x, nr, nf):
    return np.array(list(values(est.unpack(np.asarray(x), 'M1'), nr, nf).values()))


def gradient(x, nr, nf, h):
    # Alpha is coordinate 35; it has no entry in the risk gradient.
    g = np.empty((5, 35))
    for i in range(35):
        e = np.zeros(len(x))
        e[i] = h
        g[:, i] = (at(x+e, nr, nf)-at(x-e, nr, nf))/(2*h)
    return g


def compare_gradients(actual, reference):
    # Relative Euclidean norm, separately for each risk function. No cancellation
    # across risk functions. Also retain componentwise differences in the artifact.
    denominators = np.linalg.norm(reference[:3], axis=1)
    relative = np.linalg.norm(actual[:3]-reference[:3], axis=1)/denominators
    return dict(passed=bool(np.all(np.isfinite(relative)) and np.all(relative <= 1e-4)),
                relative_L2=relative.tolist(), differences=(actual-reference).tolist(),
                max_component_relative=(np.max(np.abs(actual[:3]-reference[:3])/
                    np.maximum(np.abs(reference[:3]), 1e-12), axis=1)).tolist())


def gradient_check(d, nr, nf):
    x = np.asarray(d['best']['x'])
    a = gradient(x, nr, nf, 1e-5)
    h = gradient(x, nr, nf, 1e-4)
    step_squared = gradient(x, nr, nf, 5e-5)
    richardson = (4*step_squared-h)/3
    check = compare_gradients(a, richardson)
    corrupt = a.copy()
    j = int(np.argmax(np.abs(a[0])))
    corrupt[0, j] *= 2
    negative = compare_gradients(corrupt, richardson)
    return dict(passed=bool(check['passed'] and not negative['passed']), method='Richardson (4 D(5e-5)-D(1e-4))/3',
                comparison=check, negative=dict(parameter=j, factor=2, detected=not negative['passed'], result=negative),
                centered_1e5=a.tolist(), centered_1e4=h.tolist(), richardson=richardson.tolist())


def information_columns(d, data):
    x = np.asarray(d['best']['x'])
    n = len(x)
    assert n == 36
    pats = [est.patterns(a) for a in data]
    fun = lambda a: est.objective(a, pats, 'M1', d['best']['nodes'], False)
    h = 1e-4
    eye = np.eye(n)*h
    f0 = fun(x)
    previous = np.asarray(d['information'])
    columns = {}
    for j, name in [(0, 'log_lambda_1'), (5, 'tau_1_1'), (30, 'log_theta_f_1')]:
        column = np.empty(n)
        for i in range(n):
            if i == j:
                column[i] = (fun(x+eye[i])-2*f0+fun(x-eye[i]))/h**2
            else:
                # Match frozen diagnose's order of floating-point additions.
                hi, lo = max(i, j), min(i, j)
                column[i] = (fun(x+eye[hi]+eye[lo])-fun(x+eye[hi]-eye[lo])-
                             fun(x-eye[hi]+eye[lo])+fun(x-eye[hi]-eye[lo]))/(4*h*h)
        relative = float(np.linalg.norm(column-previous[:, j])/np.linalg.norm(previous[:, j]))
        columns[name] = dict(index=j, actual=column.tolist(), inherited=previous[:, j].tolist(),
                             relative_L2=relative, passed=relative <= 1e-3)
    # The inherited matrix is already in est.pack coordinates; J=I. Were
    # coordinates y=g(x) different, H_x=J.T H_y J + sum_k score_y[k] Hessian(g_k).
    # No conversion is applied: the three independently recomputed columns agree.
    return dict(passed=all(c['passed'] for c in columns.values()), columns=columns,
                scale='est.pack: log lambda, first tau + log increments, log theta_f, alpha',
                conversion='identity J=I; no scale conversion required', step=h)


def delta(d, nr, nf):
    point = values(d['parameters'], nr, nf)
    if d['near_singular']:
        return dict(label='不可用', reason='prior observed information near singular', point=point)
    try:
        # Invert ALL 36 coordinates before removing alpha; a conditional inverse
        # of the 35x35 information block is not the requested covariance.
        full_cov = np.linalg.inv(np.asarray(d['information']))
        eig = np.linalg.eigvalsh(full_cov)
        if not np.all(np.isfinite(full_cov)) or eig[0] <= 0:
            raise ValueError('non-positive-definite inverse observed information')
        covariance = full_cov[:35, :35]
        x = np.asarray(d['best']['x'])
        g = gradient(x, nr, nf, 1e-5)
        g4 = gradient(x, nr, nf, 1e-4)
        if not np.all(np.isfinite(g)) or any(not 0 < point[k] < 1 for k in KEYS[:3]):
            raise ValueError('nonfinite gradient or point outside open probability interval')
        variances = np.einsum('ij,jk,ik->i', g, covariance, g)
        if np.any(variances < 0) or not np.all(np.isfinite(variances)):
            raise ValueError('invalid delta variances')
        result = {}
        for i, k in enumerate(KEYS):
            p = point[k]
            se = float(np.sqrt(variances[i]))
            if k in KEYS[:3]:
                se_logit = se/(p*(1-p))
                ci = expit(logit(p) + np.array([-1., 1.])*Z*se_logit).tolist()
            else:
                se_logit = None
                ci = (p + np.array([-1., 1.])*Z*se).tolist()
            result[k] = dict(point=p, se=se, se_logit=se_logit, interval=ci,
                             gradient_1e5=g[i].tolist(), gradient_1e4=g4[i].tolist(),
                             step_difference=(g[i]-g4[i]).tolist(),
                             max_abs_step_difference=float(np.max(np.abs(g[i]-g4[i]))))
        return dict(label='可用', point=point, outputs=result, full_inverse_eigenvalues=eig.tolist(),
                    covariance=covariance.tolist(), inverse_then_remove_alpha=True)
    except (np.linalg.LinAlgError, ValueError) as exc:
        return dict(label='不可用', reason=str(exc), point=point)

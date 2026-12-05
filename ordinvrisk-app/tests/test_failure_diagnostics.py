import json
import math
import os
from pathlib import Path
from statistics import NormalDist

import numpy as np
import pytest

from ordinvrisk import dmacs_scale, evaluate, pooled_risk
from ordinvrisk.api import _build_diagnostics


@pytest.fixture
def cases():
    path = Path(os.environ.get("ORDINVRISK_EXPECTED_CASES",
                               Path(__file__).with_name("expected_cases.json")))
    return json.loads(path.read_text(encoding="utf-8"))


def _evaluate(case, function=evaluate, **changes):
    return function(dict(case["params"], **changes), case["n_r"], case["n_f"])["diagnostics"]


@pytest.mark.parametrize("nr,nf,inside", [
    (1000, 2000, False), (2000, 1000, False), (1000, 500, True),
    (500, 1000, False), (30, 15, True), (20, 20, False),
])
def test_directed_sample_size_range(cases, nr, nf, inside):
    for function in (evaluate, pooled_risk):
        diag = function(cases["regular"]["params"], nr, nf)["diagnostics"]
        assert diag["in_validated_range"] is inside
        if nf > nr:
            assert "n_f/n_r=2 > 1: focal group larger than reference group" in diag["out_of_range"]
        if nr < 30 or nr > 1000:
            assert any(reason.startswith(f"n_r={nr} ") for reason in diag["out_of_range"])


@pytest.mark.parametrize("function", [evaluate, pooled_risk])
@pytest.mark.parametrize("name", ["sparse", "regular"])
def test_expected_counts(cases, name, function):
    case = cases[name]
    diag = _evaluate(case, function)
    assert abs(diag["E_min"] - case["E_min"]) <= 1e-10
    assert diag["failure_flag"] is case["failure_flag"]
    assert diag["in_validated_range"] is case["in_validated_range"]
    if function is evaluate:
        assert diag["clipped"] is case["clipped"]
    if name == "sparse":
        assert "smallest expected category count" in diag["warning"]
        assert diag["warning"].endswith("verify with mc_check().")
    else:
        assert diag["warning"] is None


def _diagnostics(tau, nr, nf, clipped):
    return _build_diagnostics(
        np.full(5, .6), np.full((5, 1), tau), np.ones(5), np.ones(5),
        1., nr, nf, 1., 1., 0., 0., clipped,
    )


def test_clipping_and_combined_warnings():
    clipped = _diagnostics(0., 30, 15, True)
    assert clipped["E_min"] >= 2 and clipped["failure_flag"]
    assert "clipped" in clipped["warning"]
    assert "smallest expected category count" not in clipped["warning"]
    multiple = _diagnostics(2., 20, 10, True)
    assert multiple["failure_flag"] and not multiple["in_validated_range"]
    assert multiple["warning"].split("; ") == [
        "smallest expected category count is below 2",
        "corrected approximation clipped",
        "Analytic approximation may be inaccurate (tail probability clipped or input outside the validated range)",
        "verify with mc_check().",
    ]


def test_count_boundary():
    at = _diagnostics(0., 4, 4, False)
    assert at["E_min"] == 2.0 and not at["failure_flag"]
    tau = NormalDist().inv_cdf(1 - 1.999 / 4) * math.sqrt(.6**2 + 1)
    below = _diagnostics(tau, 4, 4, False)
    assert below["E_min"] == pytest.approx(1.999, abs=1e-12)
    assert below["failure_flag"]


@pytest.mark.parametrize("function", [evaluate, pooled_risk])
def test_focal_variance_range(cases, function):
    diag = _evaluate(cases["regular"], function, psi=1.5)
    assert not diag["in_validated_range"] and not diag["failure_flag"]
    assert diag["out_of_range"] == [
        "psi != 1 (focal latent variance checked only in the empirical example)",
    ]


def test_degenerate_variance(cases):
    p = dict(cases["sparse"]["params"], tau=[[40.]] * 5)
    errors = []
    for function, args in [(evaluate, (30, 15)), (pooled_risk, (30, 15)), (dmacs_scale, ())]:
        with pytest.raises(ValueError) as caught:
            function(p, *args)
        errors.append(str(caught.value))
    assert errors == ["The sum-score variance is zero or not finite; risk is undefined."] * 3


def _count_by_definition(p, nr, nf):
    normal = NormalDist()
    counts = []
    for size, loading, thresholds, residual, psi in [
        (nr, p["lambda"], p["tau"], p["theta_r"], 1.),
        (nf, p.get("lambda_f", p["lambda"]), p.get("tau_f", p["tau"]), p["theta_f"], p["psi"]),
    ]:
        for lam, tau, theta in zip(loading, thresholds, residual, strict=True):
            sd = math.sqrt(lam**2 * psi + theta)
            cdf = [0., *(normal.cdf(t / sd) for t in tau), 1.]
            counts.extend(size * (right - left) for left, right in zip(cdf, cdf[1:]))
    return min(counts)


def test_cross_language_cases(cases):
    rows = []
    regular = cases["regular"]
    tau = regular["params"]["tau"]
    for name, case, changes in [
        ("sparse", cases["sparse"], {}),
        ("regular", regular, {}),
        ("focal_variance", regular, {"psi": 1.5}),
        ("group_specific", regular, {"lambda_f": [.45, .45, .6, .6, .6],
                                     "tau_f": [[t + .3 for t in row] if i < 2 else row
                                               for i, row in enumerate(tau)]}),
    ]:
        count = _count_by_definition(dict(case["params"], **changes), case["n_r"], case["n_f"])
        for function in (evaluate, pooled_risk):
            diag = _evaluate(case, function, **changes)
            assert math.isclose(diag["E_min"], count, rel_tol=1e-10)
            rows.append({"case": name, "function": function.__name__, "definition": count,
                         **{key: diag[key] for key in ("E_min", "failure_flag", "in_validated_range")}})
    output = os.environ.get("ORDINVRISK_PY_DIAGNOSTICS_OUT")
    if output:
        Path(output).write_text(json.dumps(rows, indent=2) + "\n", encoding="utf-8")

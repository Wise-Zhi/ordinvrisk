"""Canonical grid and theta-scale parameter construction."""
import csv
import hashlib
import io
import json
from itertools import product

import numpy as np
from scipy.special import ndtri


MODES = ("P0", "P1a", "P1b", "P2a", "P2b", "P3", "P4", "P5")


def canonical_json(value):
    return json.dumps(value, sort_keys=True, separators=(",", ":"), allow_nan=False)


def parameters(api, row):
    j, c, k, mode = (row[key] for key in ("J", "C", "k_ni", "mode"))
    std = np.linspace(.4, .7, j)
    thresholds = ndtri(np.arange(1, c) / c) + (.5 if row["shape"] == "skew" else 0.)
    public = api.params_from_standardized(std, np.tile(thresholds, (j, 1)), np.ones(j))
    ref = {"lambda": public["lambda"], "tau": public["tau"], "theta": public["theta_r"]}
    lam, tau, theta = (np.array(ref[key]) for key in ("lambda", "tau", "theta"))
    items = np.round(np.linspace(0, j - 1, k)).astype(int)
    assert len(np.unique(items)) == k
    sd = np.sqrt(lam[items] ** 2 + theta[items])
    if mode in ("P1a", "P1b", "P5"):
        lam[items] *= 1.3 if mode == "P1b" else .7
    if mode in ("P2a", "P2b", "P5"):
        tau[items] += (.15 if mode == "P2a" else .40) * sd[:, None]
    if mode == "P3":
        shift = np.full(k, -.40)
        shift[:k // 2] = .40
        tau[items] += (shift * sd)[:, None]
    if mode == "P4":
        tau[items] += sd[:, None] * np.linspace(.40, -.40, c - 1)
    if mode == "P5":
        theta.fill(2.25)
    assert np.all(np.diff(tau, axis=1) > 0), f"Non-increasing thresholds: {row}"
    focal = dict(zip(("lambda", "tau", "theta"), (a.tolist() for a in (lam, tau, theta))))
    return {"alpha": 0., "psi": 1., "items": items.tolist(), "r": ref, "f": focal}


def generate(api):
    rows = []
    for shape, mode, j, c in product(("skew", "symmetric"), MODES, (5, 10, 20), (2, 5, 7)):
        if mode == "P4" and c == 2:
            continue
        sizes = ((100, 100), (200, 100), (1000, 1000)) if shape == "skew" else ((200, 100),)
        for k, (nr, nf) in product((0,) if mode == "P0" else (2, (j + 1) // 2), sizes):
            row = dict(id=len(rows), shape=shape, mode=mode, J=j, C=c, k_ni=k, nr=nr, nf=nf)
            serialized = canonical_json(parameters(api, row))
            row.update(seed_position=row["id"], R=100000,
                       parameter_sha=hashlib.sha256(serialized.encode("utf-8")).hexdigest(),
                       parameters=serialized)
            rows.append(row)
    assert len(rows) == 516 and sum(row["shape"] == "skew" for row in rows) == 387
    stream = io.StringIO(newline="")
    writer = csv.DictWriter(stream, fieldnames=list(rows[0]), lineterminator="\n")
    writer.writeheader()
    writer.writerows(rows)
    return stream.getvalue()


def read(path):
    with path.open(encoding="utf-8", newline="") as stream:
        rows = list(csv.DictReader(stream))
    for row in rows:
        for key in ("id", "J", "C", "k_ni", "nr", "nf", "seed_position", "R"):
            row[key] = int(row[key])
        serialized = row["parameters"]
        assert hashlib.sha256(serialized.encode("utf-8")).hexdigest() == row["parameter_sha"]
        row["parameters"] = json.loads(serialized)
    assert [row["id"] for row in rows] == list(range(516))
    return rows


def public_parameters(row):
    p = row["parameters"]
    return {"lambda": p["r"]["lambda"], "tau": p["r"]["tau"], "theta_r": p["r"]["theta"],
            "theta_f": p["f"]["theta"], "alpha": p["alpha"], "psi": p["psi"]}


def find(rows, mode, j, c, k, nr, nf):
    matches = [row for row in rows if row["shape"] == "skew"
               and (row["mode"], row["J"], row["C"], row["k_ni"], row["nr"], row["nf"])
               == (mode, j, c, k, nr, nf)]
    assert len(matches) == 1
    return matches[0]

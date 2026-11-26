"""Deterministic SeedSequence derivation matching each paper study exactly."""
from __future__ import annotations

import numpy as np


def two_level_spawn(root_seed: int, n_conditions: int, ordinal: int, n_reps: int, start: int = 0, stop: int | None = None):
    """Exact two-level spawn tree: SeedSequence(root).spawn(n_conditions)[ordinal].spawn(n_reps)[start:stop]."""
    if stop is None:
        stop = n_reps
    return np.random.SeedSequence(root_seed).spawn(n_conditions)[ordinal].spawn(n_reps)[start:stop]


def explicit_two_level(root_seed: int, ordinal: int, start: int, stop: int):
    """Equivalent explicit spawn_key=(ordinal, rep) state construction without allocating unused siblings."""
    return [np.random.SeedSequence(root_seed, spawn_key=(ordinal, i)) for i in range(start, stop)]


def bootstrap_seed(root_seed: int, scale_index: int, rep_index: int, n_scales: int = 5, n_reps: int = 500):
    """Parametric bootstrap SeedSequence for a given bfi scale and replication."""
    return np.random.SeedSequence(root_seed).spawn(n_scales)[scale_index].spawn(n_reps)[rep_index]


def recovery_seed(root_seed: int, shape_index: int, rep_index: int, n_shapes: int = 96, n_reps: int = 100):
    """Parameter recovery SeedSequence for a given (shape, replication) pair."""
    return np.random.SeedSequence(root_seed).spawn(n_shapes)[shape_index].spawn(n_reps)[rep_index]


def seed_state_tuple(ss: np.random.SeedSequence) -> tuple[int, ...]:
    """Return canonical 4-word uint32 state tuple for exact seed-stream comparison."""
    return tuple(int(x) for x in ss.generate_state(4))

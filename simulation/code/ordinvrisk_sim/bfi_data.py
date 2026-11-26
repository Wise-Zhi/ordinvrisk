"""Loader for the psychTools bfi dataset (25 items, 6 categories, gender groups)."""
from __future__ import annotations

from pathlib import Path
import numpy as np
import pandas as pd

SCALES = ("A", "C", "E", "N", "O")


def load_bfi_scale(data_dir: str | Path, scale: str) -> list[np.ndarray]:
    """Load and reverse-key a 5-item bfi scale, returning [reference_gender_1, focal_gender_2]."""
    data_path = Path(data_dir)
    frame = pd.read_csv(data_path / "bfi.csv", index_col=0)
    dictionary = pd.read_csv(data_path / "bfi_dictionary.csv", index_col=0)
    items = [f"{scale}{j}" for j in range(1, 6)]
    subset = frame[items + ["gender"]].dropna(subset=items).copy()
    for item in items:
        if dictionary.loc[item, "Keying"] == -1:
            subset[item] = 7 - subset[item]
    return [subset.loc[subset.gender == g, items].to_numpy(dtype=int) for g in (1, 2)]

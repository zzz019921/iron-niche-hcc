"""Core functions for the tissue-level iron-handling niche framework.

Implements the per-section detection gate, library-size normalization and
log1p transform, pooled module scores, the iron sequestration index (ISI),
k-nearest-neighbor neighborhood enrichment with label permutation, and global
Moran's I. The neighborhood null permutes target labels without retaining the
target's own spatial autocorrelation (see README "Known limitations"); the
spatially structured null and bidirectional, multi-scale tests are planned.
"""
from __future__ import annotations

import json
from pathlib import Path

import numpy as np


def load_config(path: str | Path) -> dict:
    with open(path, "r", encoding="utf-8") as fh:
        return json.load(fh)


def detection_gate(X: np.ndarray, gene_names: list[str], threshold: float) -> list[str]:
    """Return genes detected in at least `threshold` fraction of columns.

    For a Visium section, X has shape (n_genes, n_spots) and detection means a
    non-zero count. The gate is applied per section, not on pooled data.
    """
    X = np.asarray(X)
    detected_fraction = (X > 0).mean(axis=1)
    return [g for g, frac in zip(gene_names, detected_fraction) if frac >= threshold]


def log1p_normalize(counts: np.ndarray, target_sum: float | None = None) -> np.ndarray:
    """Library-size normalize to a fixed target count, then log(1+x)."""
    counts = np.asarray(counts, dtype=float)
    library_size = counts.sum(axis=0, keepdims=True)
    if target_sum is None:
        target_sum = np.median(library_size[library_size > 0])
    scaled = counts / np.where(library_size == 0, 1.0, library_size) * target_sum
    return np.log1p(scaled)


def pooled_z_scores(values: np.ndarray) -> np.ndarray:
    """Pooled global z-score per gene across every spot of the pooled data."""
    mean = values.mean(axis=1, keepdims=True)
    std = values.std(axis=1, keepdims=True)
    return (values - mean) / np.where(std == 0, 1.0, std)


def module_score(z: np.ndarray, member_idx: list[int]) -> np.ndarray:
    """Mean pooled z-score of gated module members for each spot."""
    if not member_idx:
        raise ValueError("A module has no members after the detection gate.")
    return z[member_idx, :].mean(axis=0)


def iron_sequestration_index(import_score: np.ndarray,
                             storage_score: np.ndarray,
                             export_score: np.ndarray) -> np.ndarray:
    """ISI = (IMPORT + STORAGE) / 2 - EXPORT. Descriptive composite."""
    return (import_score + storage_score) / 2.0 - export_score


def knn_weights(coords: np.ndarray, k: int = 6) -> list[np.ndarray]:
    """k-nearest spatial neighbors (excluding self) for each spot."""
    coords = np.asarray(coords, dtype=float)
    neighbors = []
    for i in range(coords.shape[0]):
        d = np.linalg.norm(coords - coords[i], axis=1)
        order = np.argsort(d)
        order = order[order != i]
        neighbors.append(order[:k])
    return neighbors


def neighborhood_enrichment(source_high: np.ndarray,
                            target_high: np.ndarray,
                            neighbors: list[np.ndarray],
                            n_perm: int = 999,
                            seed: int = 20260517) -> dict:
    """Fraction of target-high neighbors around source-high spots.

    Observed statistic is compared against `n_perm` unrestricted permutations
    of the target labels; p = (1 + #perm >= obs) / (1 + n_perm).
    """
    rng = np.random.default_rng(seed)
    source_high = np.asarray(source_high, dtype=bool)
    target_high = np.asarray(target_high, dtype=bool)

    def statistic(target_labels: np.ndarray) -> float:
        vals = []
        for i in np.where(source_high)[0]:
            nb = neighbors[i]
            if len(nb):
                vals.append(target_labels[nb].mean())
        return float(np.mean(vals)) if vals else np.nan

    observed = statistic(target_high)
    permuted = np.empty(n_perm)
    perm_labels = target_high.copy()
    for b in range(n_perm):
        perm_labels = rng.permutation(perm_labels)
        permuted[b] = statistic(perm_labels)

    p_value = (1 + np.sum(permuted >= observed)) / (1 + n_perm)
    return {"observed": observed, "permutation_p": float(p_value),
            "permuted": permuted.tolist()}


def moran_i(values: np.ndarray, neighbors: list[np.ndarray]) -> float:
    """Global Moran's I on a k-nearest-neighbor, row-standardized weights."""
    x = np.asarray(values, dtype=float)
    n = x.shape[0]
    x = x - x.mean()
    denom = (x ** 2).sum()

    numerator = 0.0
    w_total = 0.0
    for i, nb in enumerate(neighbors):
        w = 1.0 / len(nb)
        w_total += w * len(nb)
        for j in nb:
            numerator += w * x[i] * x[j]

    return float((n / w_total) * (numerator / denom))


def residualize_on_hypoxia(metric: np.ndarray, hypoxia: np.ndarray) -> np.ndarray:
    """Residuals of a metric regressed on a gated hypoxia score (with intercept)."""
    A = np.column_stack([np.ones_like(hypoxia), hypoxia])
    beta, *_ = np.linalg.lstsq(A, metric, rcond=None)
    return metric - A @ beta

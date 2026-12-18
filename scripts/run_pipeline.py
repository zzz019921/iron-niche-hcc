"""Pipeline entry point.

Reads a 10x Visium section (filtered feature-barcode matrix plus spatial
coordinates), applies the per-section gate, normalization and scoring, runs
the prespecified TF-TFRC primary endpoint and global Moran's I, and writes a
per-section JSON summary. Point this at a local Visium directory; the public
archives are listed in the README and are not redistributed here.
"""
from __future__ import annotations

import argparse
import json
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "src"))

import numpy as np  # noqa: E402

from iron_niche import (  # noqa: E402
    detection_gate,
    iron_sequestration_index,
    knn_weights,
    load_config,
    log1p_normalize,
    moran_i,
    module_score,
    neighborhood_enrichment,
    pooled_z_scores,
    residualize_on_hypoxia,
)


def read_visium(section_dir: Path):
    """Minimal 10x reader; prefers scanpy when available."""
    try:
        import scanpy as sc

        adata = sc.read_10x_h5(str(section_dir / "filtered_feature_bc_matrix.h5"))
        coords = adata.obsm["spatial"]
        return adata.var_names.to_list(), adata.X.toarray().T, coords
    except Exception:
        raise SystemExit(
            "Provide a Visium folder with filtered_feature_bc_matrix.h5; "
            "install scanpy (see requirements.txt) to read it."
        )


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("section_dir")
    parser.add_argument("--config", default=str(Path(__file__).resolve().parents[1]
                                               / "config" / "gene_modules.json"))
    parser.add_argument("--out", default="section_summary.json")
    args = parser.parse_args()

    cfg = load_config(args.config)
    gene_names, counts, coords = read_visium(Path(args.section_dir))

    kept = detection_gate(counts, gene_names, cfg["detection_gate"]["threshold"])
    kept_idx = {g: gene_names.index(g) for g in kept}
    norm = log1p_normalize(counts)
    z = pooled_z_scores(norm)

    scores = {}
    for module, members in cfg["modules"].items():
        idx = [kept_idx[g] for g in members if g in kept_idx]
        if idx:
            scores[module] = module_score(z, idx)

    isi = iron_sequestration_index(scores["IMPORT"], scores["STORAGE"],
                                   scores["EXPORT"])
    neighbors = knn_weights(coords, k=cfg["neighbors_k"])

    primary = cfg["spatial_pairs"][0]
    src = norm[kept_idx[primary["source"]]] > np.median(norm[kept_idx[primary["source"]]])
    tgt = norm[kept_idx[primary["target"]]] > np.median(norm[kept_idx[primary["target"]]])
    enrichment = neighborhood_enrichment(src, tgt, neighbors,
                                         n_perm=cfg["n_permutations"],
                                         seed=cfg["seed"])

    summary = {
        "n_spots": int(counts.shape[1]),
        "n_genes_retained": len(kept),
        "primary_endpoint": primary,
        "neighborhood_enrichment": {k: v for k, v in enrichment.items()
                                    if k != "permuted"},
        "moran_I": {m: moran_i(v, neighbors) for m, v in scores.items()},
        "moran_I_ISI": moran_i(isi, neighbors),
        "moran_I_ISI_hypoxia_residual": moran_i(
            residualize_on_hypoxia(isi, scores["HYPOXIA"]), neighbors),
    }
    with open(args.out, "w", encoding="utf-8") as fh:
        json.dump(summary, fh, indent=2)
    print("wrote", args.out)


if __name__ == "__main__":
    main()

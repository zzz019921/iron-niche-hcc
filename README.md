# Spatial transcriptomic mapping of iron-handling programs and TF–TFRC covariation in HCC

Companion code for *Spatial transcriptomic mapping of iron-handling programs and
TF–TFRC covariation in hepatocellular carcinoma*. The framework maps
mechanism-defined iron-related transcriptional programs in two 10x Visium
datasets and examines TF–TFRC neighborhood enrichment as the leading spatial
analysis, with HAMP–SLC40A1, the LCN2 self-cluster and the iron sequestration
index (ISI) as secondary endpoints.

This is a transcript-level, hypothesis-generating analysis. Proximity between
transcript signals is not evidence of ligand binding, directed iron transfer or
ferroptotic activity.

## Scope of this archive

Only the **core per-section spatial framework** is included here: module
definitions, the detection gate, normalization and scores, neighborhood
permutation tests, Moran's I and hypoxia adjustment, with the pinned
computational environment. The scripts for the secondary single-cell, bulk,
GDSC2 and survival analyses, the 5% and 20% gate sensitivity runs, and the
complete Figure 1–6 generation and figure source data are **not yet archived**
and will be released as a complete, versioned archive after the source matrices
and scripts are assembled. This repository therefore supports reproduction of
the core spatial analysis rather than every secondary result.

## Data

Public archives are **not redistributed** here. Download them from GEO and place
them under a local `data/` directory (ignored by git):

| Dataset | Role | Source |
|---|---|---|
| GSE281759 | Untreated multi-region Visium, 17 sections / 4 patients | GEO |
| GSE238264 | Neoadjuvant cabozantinib–nivolumab Visium, 7 patients, 17,292 spots | GEO |
| GSE149614 | Single-cell HCC atlas, 71,915 cells (deconvolution reference) | GEO |
| GDSC2 | Drug sensitivity of liver-cancer cell lines | Sanger |

Raw sequencing data for GSE238264 remain access-controlled by the original
study; the deposited processed matrices are used.

## Repository layout

```
config/gene_modules.json   Mechanism-defined modules, AFS panel, pairs and markers
src/iron_niche.py          Gate, normalization, scores, ISI, enrichment, Moran's I
scripts/run_pipeline.py    Per-section entry point
environment.yml, requirements.txt   Pinned computational environment
```

## Setup and run

```bash
conda env create -f environment.yml
conda activate iron-niche
python scripts/run_pipeline.py path/to/visium_section --out section_summary.json
```

The fixed random seed is `20260517`; figures in the manuscript were exported at
300 dpi. A fixed core gene set is maintained, while the effective members after
each section's detection gate are reported separately; gated genes are excluded
rather than imputed.

## What is implemented versus planned

Implemented here:

- Per-section detection gate (10%)
- Library-size normalization to a fixed target count followed by log(1+x)
- Pooled global z-score module scores and the descriptive ISI
- k-nearest-neighbor (k=6) neighborhood enrichment with label permutation
- Global Moran's I and hypoxia-residual Moran's I

Planned (require the source count matrices; not executed in this archive):

- Spatially structured null: toroidal shifts, block permutation or a fitted
  spatial point-process model, reporting observed enrichment magnitudes
- Bidirectional and multi-scale tests at approximately 55, 110 and 220 µm
- Patient-level mixed-effects models with patient as a random effect and sections
  nested, reporting patient-level effects and 95% confidence intervals
- Matched negative controls: non-interacting pairs matched for detection rate,
  mean expression and Moran's I; ligand–receptor identity permutation; known
  immune axes; separate tumor, stromal and adjacent-tissue testing
- Reference-based deconvolution with spacexr/RCTD and cell2location, local
  Moran and Getis-Ord Gi* hotspots, and spatially constrained communication
  (COMMOT)
- Direct iron measurements (Perls' Prussian blue, Fe²⁺ probe, LA-ICP-MS),
  multiplex immunofluorescence, and perturbation / organoid validation

## Known limitations

1. The enrichment null permutes target labels without retaining the target's
   own spatial autocorrelation; where TFRC forms a strong spatial gradient, a
   shared gradient can produce enrichment and p-values may be anti-conservative.
2. No reverse-direction test is performed, so the result is covariation rather
   than directed movement, and matched non-interacting controls are not yet
   evaluated.
3. Visium spots are multicellular; without deconvolution, marker scores are not
   cell-fraction estimates and within-cell co-expression cannot be separated
   from cross-cell proximity.
4. The metallothioneins (MT1G/MT2A) and ceruloplasmin (CP) are broad metal/redox
   markers rather than iron-specific components, and the post hoc AFS panel
   risks circular reasoning.
5. The AKR1C3–β-TrCP–TFRC regulatory edge acts at the protein level without
   changing TFRC mRNA and is invisible to spatial transcriptomics.
6. Pooled z-scores support internal ranking but not absolute cross-patient
   comparisons, and no experiment directly measures iron or lipid peroxidation.

## License

MIT. See [LICENSE](LICENSE).

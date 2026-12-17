# Melanoma miRNome meta-Analysis

Code, metadata, and processed summary outputs supporting the manuscript:

> **"Meta-analysis of the melanoma miRNome identifies consensus signatures of malignant transformation and tumor ulceration regulating metabolic plasticity and stress resistance"**
>
> *Repository archive (Zenodo):* `https://doi.org/[Zenodo DOI]`  
> *Source code (GitHub):* `[GitHub Repository URL]`

---

## 1. Repository Structure

```text
├── README.md
├── sessionInfo.txt
├── 01_metadata_and_preprocessing/
│   └── BASE_ANALYSIS.R  			             # Representative preprocessing, QC & limma pipeline
├── 02_meta_analysis/
│   ├── MA_diag.R                                # Random-effects meta-analysis: PM vs. BN (k = 3)
│   └── MA_ulc.R                                 # Random-effects meta-analysis: UM vs. NUM (k = 4)
├── 03_functional_enrichment/
│   ├── functional_enrichment.R                  # mdgsa (GO-BP & Reactome), biomaRt & simplifyEnrichment
│   └── read_results.R                           # Filtering by padj/LOR and dotplot generation
└── 04_networks_and_provenance/
    └── net_craft.R		                         # Tripartite miRTarBase/TarBase target filtering & GO clustering


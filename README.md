# Melanoma miRNome meta-Analysis

Code, metadata, and processed summary outputs supporting the manuscript:

> **"Meta-analysis of the melanoma miRNome identifies consensus signatures of malignant transformation and tumor ulceration regulating metabolic plasticity and stress resistance"**
>
> *Repository archive (Zenodo):* `https://doi.org/[Zenodo DOI]`  
> *Source code (GitHub):* `[GitHub Repository URL]`

---

## 1. Repository Structure

```text
.
├── README.md
├── sessionInfo.txt
├── 01_metadata_and_preprocessing/
│   ├── BASE_ANALYSIS.R  			 # Representative preprocessing, QC & limma pipeline
│   └── metadata/                                # Sample-level metadata and inclusion decisions
│       ├── E-MTAB-4915_metadata.csv
│       ├── GSE34460_metadata.csv
│       ├── GSE62370_metadata.csv
│       ├── GSE62371_metadata.csv
│       ├── GSE211090_metadata.csv
│       └── GSE211092_metadata.csv
├── 02_meta_analysis/
│   ├── MA_diagnosis.R                           # Random-effects meta-analysis: PM vs. BN (k = 3)
│   └── MA_ulceration.R                          # Random-effects meta-analysis: UM vs. NUM (k = 4)
├── 03_functional_enrichment/
│   ├── functional_enrichment.R                  # mdgsa (GO-BP & Reactome), biomaRt & simplifyEnrichment
│   └── read_results.R                           # Filtering by padj/LOR and dotplot generation
└── 04_networks_and_provenance/
    └── net_craft.R		                 # Tripartite miRTarBase/TarBase target filtering & GO clustering
```text
